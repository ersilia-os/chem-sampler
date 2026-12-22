import contextlib
import dataclasses
import logging
import math
import os
from dataclasses import dataclass

import pandas as pd

from . import execution
from .models._smiles import inchikey
from .models.annotator import NEEDS_SEED, TanimotoAnnotator
from .models.sampler import SamplerPool
from .models.spec import (
    AnnotatorDirection,
    AnnotatorSpec,
    Cutoff,
    Direction,
    has_cutoff,
)
from .utils.logging import logger
from .utils.similarity import tanimoto_to_seed

_RESERVED_COLUMNS = {
    "smiles",
    "seed",
    "source",
    "cutoff_satisfied",
    "guardrails_satisfied",
    "nearest_seed",
    "tanimoto_to_seed",
}

#: What stops a run midway: Ctrl-C, or a model that fails. The rounds finished
#: before it travel on the exception, so the caller can still save them.
_STOPS = (KeyboardInterrupt, RuntimeError, ValueError)


def name_seeds(seeds) -> dict[str, str]:
    """The seeds by id: `s0`, `s1`, ... in the order given."""
    return {f"s{k}": smiles for k, smiles in enumerate(seeds)}


def _seed_keys(seeds: dict[str, str]) -> set[str]:
    """The seeds' InChIKeys, which must all be different."""
    by_key: dict[str, str] = {}
    for seed, smiles in seeds.items():
        key = inchikey(smiles)
        if key is None:
            continue
        if key in by_key:
            raise ValueError(
                f"seeds {by_key[key]} and {seed} are the same molecule (InChIKey {key})"
            )
        by_key[key] = seed
    return set(by_key)


def hill_climb(
    samplers,
    annotators: list[AnnotatorSpec],
    seeds,
    *,
    n_rounds: int = 5,
    tolerance: float = 0.0,
    checkpoint: str | os.PathLike | None = None,
) -> tuple[pd.DataFrame, dict[int, pd.DataFrame]]:
    """
    Iteratively improve seed molecules by alternating sampling and scoring.

    Round 0 scores the seeds. In every later round, each seed's current best
    molecule goes to every sampler, and what they propose is scored by every
    annotator. The seeds advance side by side but independently: each is climbed
    from its own candidates only. A candidate with the InChIKey of any of the
    seeds is dropped before it is scored: a run never ends where one started.

    Exactly one annotator is *primary*: the one optimized. Every other one is a
    *guard-rail*, a hard constraint: a candidate that does not satisfy its cutoff
    or range is never eligible to win, in any round, and it takes no part in the
    optimization itself. A molecule an annotator cannot score keeps an empty
    value: it stays in the round's table, but it cannot win.

    Among a seed's candidates that satisfy every guard-rail, the best primary
    value (highest for direction "higher", lowest for "lower") wins. It becomes
    that seed's new best, and what its next round starts from, if it beats the
    current best by more than `tolerance`. A seed stops when a round does not
    improve it, when no candidate is eligible, when the primary's cutoff is met,
    or after `n_rounds`; the run ends when every seed has stopped. A primary
    whose cutoff is NaN has no cutoff: it is optimized until a round does not
    improve or the rounds run out. An infinite cutoff never stops a seed early
    either.

    A `TanimotoAnnotator` (`rdkit,tanimoto`) scores each candidate's highest
    similarity to any of the seeds, and works like any other annotator.

    Parameters
    ----------
    samplers : object or list of objects
        What proposes candidates: one or more objects with a `model_id` and a
        `sample(smiles) -> list[str]` method (e.g. `HubSampler`, a generative or
        similarity-search model).
    annotators : list[AnnotatorSpec]
        Exactly one primary; the rest are guard-rails.
    seeds : str or list[str]
        SMILES of the starting molecules. They are named `s0`, `s1`, ... in
        order. One the primary cannot score is not climbed.
    n_rounds : int, optional
        Maximum rounds to run, by default 5.
    tolerance : float, optional
        Minimum margin a round must beat a seed's current best by to count as an
        improvement, by default 0.0.
    checkpoint : str or path-like, optional
        A folder where each round's table is written as `round<n>.csv` as soon
        as it is made, and from which rounds already there are read back instead
        of being run again. A run stopped midway, even killed, continues where
        it stopped when called again with the same arguments and folder (see
        Notes).

    Returns
    -------
    summary : pandas.DataFrame
        One row per round and seed climbed in it, with columns `round`, `seed`,
        `smiles` (the round's winner), `score` (its primary value) and
        `is_new_best`.
    candidates_by_round : dict[int, pandas.DataFrame]
        Every round's table (round 0 is the seeds): one row per seed and
        candidate, seed by seed, best first. Columns: `smiles`, `seed` (the
        seed's id), `source` (the samplers that proposed it), one column per
        `annotators` entry's `annotator_id`, `nearest_seed` (only with a
        `TanimotoAnnotator`: the seed its value is about), `cutoff_satisfied`
        (the primary's; empty when it has no cutoff), `guardrails_satisfied`
        (True when every guard-rail is satisfied; only such candidates can win)
        and `tanimoto_to_seed` (always against the row's own seed, never its
        best-so-far molecule).

    Raises
    ------
    ValueError
        If there is no sampler or no seed, two seeds have the same InChIKey,
        `annotators` is empty, has no primary
        or more than one, has duplicate or reserved `annotator_id` values, or
        the primary can score none of the seeds.

    Notes
    -----
    A run stopped midway by Ctrl-C (`KeyboardInterrupt`) or a failing model
    (`RuntimeError`, `ValueError`) re-raises that exception with the rounds
    finished before it as `partial`: the `(summary, candidates_by_round)` pair
    this function would have returned. It is absent when no round finished.

    With `checkpoint`, nothing but the round tables needs saving to continue: a
    round's winners and when to stop are worked out from the tables, so rounds
    read back lead to exactly the state the first call reached. The round that
    was interrupted is run again whole. Calling again with other arguments than
    the first time gives a run that neither call describes.
    """
    if not isinstance(samplers, (list, tuple)):
        samplers = [] if samplers is None else [samplers]
    if not samplers:
        raise ValueError("give at least one sampler")
    seeds = name_seeds([seeds] if isinstance(seeds, str) else seeds or [])
    if not seeds:
        raise ValueError("give at least one seed")
    seed_keys = _seed_keys(seeds)
    _validate_annotators(annotators)
    annotators = _against(annotators, seeds)
    primary = _primary(annotators)
    _warn_if_pointless(primary)
    pool = SamplerPool(samplers)

    history: list[dict] = []
    tables: dict[int, pd.DataFrame] = {}
    try:
        table = _saved_round(checkpoint, 0, annotators)
        if table is None:
            table = _seed_round(seeds, annotators)
            _save_round(checkpoint, 0, table)
        else:
            logger.info("Round 0: the seeds' scores, from round0.csv")
        tables[0] = table
        climbs = _start_climbs(table, annotators, history)
        if not climbs:
            raise ValueError(
                f"{primary.annotator_id!r} could not score any of the seeds: "
                "nothing to improve on"
            )

        for round_num in range(1, n_rounds + 1):
            if not climbs:
                break
            table = _saved_round(checkpoint, round_num, annotators)
            if table is None:
                current = {seed: climb.smiles for seed, climb in climbs.items()}
                table = _new_round(
                    pool, annotators, seeds, seed_keys, current, round_num
                )
                _save_round(checkpoint, round_num, table)
            else:
                logger.info(
                    f"Round {round_num}: {len(table)} candidates, from "
                    f"round{round_num}.csv"
                )
            climbs = {
                seed: climb
                for seed, climb in climbs.items()
                if _advance(
                    climb,
                    table[table["seed"] == seed],
                    primary,
                    tolerance,
                    round_num,
                    history,
                )
            }
            tables[round_num] = table
    except _STOPS as error:
        if history:
            error.partial = (_summary(history), tables)
        raise
    return _summary(history), tables


def annotate(smiles: str, annotators: list[AnnotatorSpec], seeds=None) -> pd.DataFrame:
    """
    Score one molecule against a set of annotators.

    A fast, single-shot counterpart to `hill_climb`: no sampling, no rounds.
    Useful for checking a candidate seed's baseline, or spot-checking any
    molecule, before committing to samplers and a full run.

    Parameters
    ----------
    smiles : str
        SMILES of the molecule to score.
    annotators : list[AnnotatorSpec]
        At least one, with at most one primary. See `hill_climb` for the shared
        invariants (unique, non-reserved `annotator_id` values).
    seeds : str or list[str], optional
        The seeds a `TanimotoAnnotator` compares `smiles` with.

    Returns
    -------
    pandas.DataFrame
        Exactly one row: `smiles`, `source` (always "input"), one column per
        `annotators` entry's `annotator_id` (`NaN` where that annotator can't
        score `smiles`), `nearest_seed` (only with a `TanimotoAnnotator`),
        `cutoff_satisfied` (the primary's; empty without a primary or a cutoff)
        and `guardrails_satisfied`.

    Raises
    ------
    ValueError
        If `annotators` is empty, has more than one primary or duplicate/reserved
        `annotator_id` values, or has a `TanimotoAnnotator` and no `seeds` are
        given.
    """
    _validate_annotators(annotators, need_primary=False)
    seeds = name_seeds([seeds] if isinstance(seeds, str) else seeds or [])
    annotators = _against(annotators, seeds)
    values = {
        spec.annotator_id: found.get(smiles, float("nan"))
        for spec, found in zip(
            annotators,
            execution.current().map(
                lambda spec: spec.annotator.score([smiles]), annotators
            ),
        )
    }
    nearest = _nearest_seeds(annotators, [smiles])
    row = {"smiles": smiles, "source": "input"}
    row |= _judged(values, annotators, None if nearest is None else nearest.get(smiles))
    return pd.DataFrame([row])


def write_results(
    summary: pd.DataFrame,
    candidates_by_round: dict[int, pd.DataFrame],
    output_dir: str,
) -> None:
    """
    Write a `hill_climb()` result as `summary.csv` plus `round<n>.csv` per round.

    Parameters
    ----------
    summary : pandas.DataFrame
        First element of `hill_climb()`'s return value.
    candidates_by_round : dict[int, pandas.DataFrame]
        Second element of `hill_climb()`'s return value.
    output_dir : str
        Created (including parents) if missing. Files of the same name are
        overwritten; any other files already present are left alone.
    """
    os.makedirs(output_dir, exist_ok=True)
    summary.to_csv(os.path.join(output_dir, "summary.csv"), index=False)
    for round_num, round_table in candidates_by_round.items():
        round_table.to_csv(
            os.path.join(output_dir, f"round{round_num}.csv"), index=False
        )


# --- the round tables ---------------------------------------------------------------


def _table_columns(annotators: list[AnnotatorSpec]) -> list[str]:
    """The columns of a round's table, in order."""
    columns = ["smiles", "seed", "source"]
    columns += [spec.annotator_id for spec in annotators]
    if _tanimotos(annotators):
        columns.append("nearest_seed")
    return [*columns, "cutoff_satisfied", "guardrails_satisfied", "tanimoto_to_seed"]


def _saved_round(
    checkpoint, round_num: int, annotators: list[AnnotatorSpec]
) -> pd.DataFrame | None:
    """
    The table a stopped run saved for this round, or None when it has none.

    Read back exactly as it was made (every float to the last digit, only empty
    cells as missing), so the round's winners and everything after it come out
    as they did the first time.
    """
    if checkpoint is None:
        return None
    path = os.path.join(checkpoint, f"round{round_num}.csv")
    if not os.path.isfile(path):
        return None
    table = pd.read_csv(
        path,
        float_precision="round_trip",
        keep_default_na=False,
        na_values=[""],
        dtype={"smiles": str, "seed": str, "source": str, "nearest_seed": str},
    )
    columns = _table_columns(annotators)
    if list(table.columns) != columns:
        raise ValueError(
            f"{path} was not made by this run's annotators and options: it has "
            f"columns {list(table.columns)}, this run makes {columns}"
        )
    return table


def _save_round(checkpoint, round_num: int, table: pd.DataFrame) -> None:
    """Write a round's table whole, then rename it: a killed run leaves no half file."""
    if checkpoint is None:
        return
    os.makedirs(checkpoint, exist_ok=True)
    path = os.path.join(checkpoint, f"round{round_num}.csv")
    table.to_csv(path + ".partial", index=False)
    os.replace(path + ".partial", path)


def _summary(history: list[dict]) -> pd.DataFrame:
    return pd.DataFrame(
        history, columns=["round", "seed", "smiles", "score", "is_new_best"]
    )


def _judged(
    values: dict[str, float], annotators: list[AnnotatorSpec], nearest: str | None
) -> dict:
    """A molecule's cells: every annotator's value, then whether the cutoffs are met.

    `cutoff_satisfied` is the primary's (NaN without a primary or a cutoff); the
    guard-rails decide `guardrails_satisfied`.
    """
    primary = _primary(annotators)
    guards = _guards(annotators)
    cells = dict(values)
    if _tanimotos(annotators):  # NaN, as an empty cell reads back
        cells["nearest_seed"] = float("nan") if nearest is None else nearest
    cells["cutoff_satisfied"] = (
        _cutoff_satisfied(values[primary.annotator_id], primary)
        if primary is not None and has_cutoff(primary)
        else float("nan")
    )
    cells["guardrails_satisfied"] = all(
        _cutoff_satisfied(values[spec.annotator_id], spec) for spec in guards
    )
    return cells


def _round_table(
    sources: dict[str, dict[str, str]],
    seeds: dict[str, str],
    annotators: list[AnnotatorSpec],
) -> pd.DataFrame:
    """
    Score a round's molecules and lay them out, seed by seed, best first.

    `sources` gives, for each seed's id, its molecules and what proposed each.
    A molecule two seeds share is a row (and a calculation) of each.
    """
    molecules = {seed: list(found) for seed, found in sources.items() if found}
    pairs = [(seed, spec) for seed in molecules for spec in annotators]

    def score(pair):
        seed, spec = pair
        with execution.for_seed(seed):
            return spec.annotator.score(molecules[seed])

    # one call per seed and annotator: side by side on a cluster
    scores = {
        (seed, spec.annotator_id): found
        for (seed, spec), found in zip(pairs, execution.current().map(score, pairs))
    }
    rows = []
    for seed, found in molecules.items():
        to_seed = tanimoto_to_seed(seeds[seed], found)
        nearest = _nearest_seeds(annotators, found) or {}
        for smiles in found:
            values = {
                spec.annotator_id: scores[seed, spec.annotator_id].get(
                    smiles, float("nan")
                )
                for spec in annotators
            }
            rows.append(
                {
                    "smiles": smiles,
                    "seed": seed,
                    "source": sources[seed][smiles],
                    **_judged(values, annotators, nearest.get(smiles)),
                    "tanimoto_to_seed": to_seed.get(smiles, float("nan")),
                }
            )
    table = pd.DataFrame(rows, columns=_table_columns(annotators))
    return _sorted(table, _primary(annotators), list(molecules))


def _sorted(
    table: pd.DataFrame, primary: AnnotatorSpec, seeds: list[str]
) -> pd.DataFrame:
    """Order the rows seed by seed, and each seed's best first by the primary.

    Molecules the primary could not score come last (pandas' default for NaN).
    """
    order = []
    for seed in seeds:
        values = table.loc[table["seed"] == seed, primary.annotator_id]
        order += values.sort_values(
            ascending=primary.direction == "lower", kind="stable"
        ).index.tolist()
    return table.loc[order].reset_index(drop=True)


# --- the rounds ------------------------------------------------------------------------


@dataclass
class _Climb:
    """One seed's climb: its id, and its best molecule so far."""

    seed: str
    smiles: str
    score: float


@contextlib.contextmanager
def _hushed(level: int):
    """Without --verbose, hide the lines each model logs below `level`."""
    if not logger._quiet_mode:
        yield
        return
    previous = logger.logger.level
    logger.logger.setLevel(level)
    try:
        yield
    finally:  # a run stopped here must not leave the log silenced
        logger.logger.setLevel(previous)


def _seed_round(seeds: dict[str, str], annotators: list[AnnotatorSpec]) -> pd.DataFrame:
    """Round 0: the seeds themselves, scored."""
    sources = {seed: {smiles: "seed"} for seed, smiles in seeds.items()}
    with _hushed(logging.WARNING), execution.stage("Round 0 · annotation"):
        return _round_table(sources, seeds, annotators)


def _start_climbs(
    table: pd.DataFrame, annotators: list[AnnotatorSpec], history: list[dict]
) -> dict[str, _Climb]:
    """The climb of every seed the primary could score, from round 0's table."""
    primary = _primary(annotators)
    climbs = {}
    for _, row in table.iterrows():
        seed, score = row["seed"], row[primary.annotator_id]
        scored = not math.isnan(score)
        history.append(
            {
                "round": 0,
                "seed": seed,
                "smiles": row["smiles"],
                "score": score,
                "is_new_best": scored,
            }
        )
        if not scored:
            logger.warning(
                f"Round 0, {seed}: {primary.annotator_id} could not score "
                f"{row['smiles']}; this seed is left out of the next rounds"
            )
            continue
        logger.info(f"Round 0, {seed}: score = {score}")
        failing = [
            spec.annotator_id
            for spec in _guards(annotators)
            if not _cutoff_satisfied(row[spec.annotator_id], spec)
        ]
        if failing:
            logger.warning(
                f"Round 0, {seed}: the seed does not satisfy the guard-rail(s) "
                f"{', '.join(failing)}; its candidates must."
            )
        climbs[seed] = _Climb(seed, row["smiles"], score)
    return climbs


def _new_round(
    pool: SamplerPool,
    annotators: list[AnnotatorSpec],
    seeds: dict[str, str],
    seed_keys: set[str],
    current: dict[str, str],
    round_num: int,
) -> pd.DataFrame:
    """Run one round's models: candidates around each seed's current molecule, scored."""
    logger.info(
        f"Round {round_num}: {len(current)} seed(s) x {len(pool.samplers)} sampler(s)"
    )
    with (
        _hushed(logging.ERROR),
        execution.stage(f"Round {round_num} · sampling"),
    ):
        by_seed = pool.sample(current)

    sources = {}
    for seed, by_model in by_seed.items():
        models: dict[str, list[str]] = {}
        for model_id, found in by_model.items():
            for smiles in found:
                models.setdefault(smiles, []).append(model_id)
        new = {
            smiles: "|".join(ids)
            for smiles, ids in models.items()
            if inchikey(smiles) not in seed_keys
        }
        if len(new) < len(models):
            logger.info(
                f"Round {round_num}, {seed}: {len(models) - len(new)} candidate(s) "
                "dropped, the same molecule as a seed (InChIKey)"
            )
        sources[seed] = new

    with (
        _hushed(logging.WARNING),
        execution.stage(f"Round {round_num} · annotation"),
    ):
        return _round_table(sources, seeds, annotators)


def _advance(
    climb: _Climb,
    candidates: pd.DataFrame,
    primary: AnnotatorSpec,
    tolerance: float,
    round_num: int,
    history: list[dict],
) -> bool:
    """Take a round's candidates into a seed's climb; whether it goes on."""
    aid = primary.annotator_id
    where = f"Round {round_num}, {climb.seed}"
    if candidates.empty:
        logger.warning(f"{where}: no candidates generated, stopping.")
        return False
    eligible = candidates[
        candidates["guardrails_satisfied"].astype(bool) & candidates[aid].notna()
    ]
    if eligible.empty:
        logger.warning(f"{where}: no eligible candidate, stopping.")
        return False
    winner = eligible.iloc[0]  # the table is sorted, best first
    score = winner[aid]
    met = has_cutoff(primary) and _cutoff_satisfied(score, primary)
    if has_cutoff(primary) and not met:
        logger.warning(f"{where}: {aid} {score:.4g} (cutoff {primary.cutoff} not met)")

    improved = _improved(score, climb.score, primary.direction, tolerance)
    history.append(
        {
            "round": round_num,
            "seed": climb.seed,
            "smiles": winner["smiles"],
            "score": score,
            "is_new_best": improved,
        }
    )
    if not improved:
        logger.info(f"{where}: no improvement, stopping.")
        return False
    logger.success(f"{where}: improved to {score:.4g} ({len(candidates)} candidates)")
    climb.smiles, climb.score = winner["smiles"], score
    # an infinite cutoff, like none (NaN), never stops a climb early
    if met and math.isfinite(primary.cutoff):
        logger.info(f"{where}: cutoff {primary.cutoff} satisfied, stopping.")
        return False
    return True


# --- the annotators -------------------------------------------------------------------------


def _primaries(annotators: list[AnnotatorSpec]) -> list[AnnotatorSpec]:
    return [spec for spec in annotators if spec.priority == "primary"]


def _primary(annotators: list[AnnotatorSpec]) -> AnnotatorSpec | None:
    """The one annotator a run optimizes, or None (only `annotate` allows none)."""
    primaries = _primaries(annotators)
    return primaries[0] if primaries else None


def _guards(annotators: list[AnnotatorSpec]) -> list[AnnotatorSpec]:
    """The guard-rails: constraints every candidate must satisfy."""
    return [spec for spec in annotators if spec.priority == "guard-rail"]


def _validate_annotators(
    annotators: list[AnnotatorSpec], need_primary: bool = True
) -> None:
    """Check the list-level invariants hill_climb depends on."""
    if not annotators:
        raise ValueError("annotators must not be empty")
    primaries = [spec.annotator_id for spec in _primaries(annotators)]
    if need_primary and not primaries:
        raise ValueError(
            "a primary annotator is required: guard-rails are not optimized"
        )
    if len(primaries) > 1:
        raise ValueError(
            f"one primary annotator only, got {len(primaries)} "
            f"({', '.join(primaries)}): make the others guard-rails"
        )

    ids = [spec.annotator_id for spec in annotators]
    if len(set(ids)) != len(ids):
        raise ValueError("annotators must have unique annotator_id values")

    reserved = _RESERVED_COLUMNS & set(ids)
    if reserved:
        raise ValueError(
            f"annotator_id cannot be one of the reserved names: {reserved}"
        )


def _tanimotos(annotators: list[AnnotatorSpec]) -> list[AnnotatorSpec]:
    return [s for s in annotators if isinstance(s.annotator, TanimotoAnnotator)]


def _against(
    annotators: list[AnnotatorSpec], seeds: dict[str, str]
) -> list[AnnotatorSpec]:
    """The annotators, with every Tanimoto one comparing molecules to these seeds."""
    tanimotos = _tanimotos(annotators)
    if tanimotos and not seeds:
        raise ValueError(NEEDS_SEED)
    return [
        dataclasses.replace(s, annotator=s.annotator.against(seeds))
        if s in tanimotos
        else s
        for s in annotators
    ]


def _nearest_seeds(
    annotators: list[AnnotatorSpec], smiles_list: list[str]
) -> dict[str, str] | None:
    """The seed each molecule is most similar to; None without a Tanimoto annotator."""
    tanimotos = _tanimotos(annotators)
    return tanimotos[0].annotator.nearest(smiles_list) if tanimotos else None


def _warn_if_pointless(primary: AnnotatorSpec) -> None:
    if _tanimotos([primary]) and primary.direction == "higher":
        logger.warning(
            f"{primary.annotator_id} (higher) is the primary: nothing can be more "
            "similar to a seed than the seed itself (1.0), so the run cannot "
            "improve on it"
        )


def _value_satisfies(
    value: float, cutoff: Cutoff, direction: AnnotatorDirection
) -> bool:
    """A missing (NaN) value always fails, regardless of how permissive the cutoff is."""
    if value is None or math.isnan(value):
        return False
    if direction == "range":
        low, high = cutoff
        return low <= value <= high
    if direction == "higher":
        return value >= cutoff
    return value <= cutoff


def _cutoff_satisfied(value: float, spec: AnnotatorSpec) -> bool:
    """`_value_satisfies` against one annotator's own cutoff/direction."""
    return _value_satisfies(value, spec.cutoff, spec.direction)


def _improved(
    candidate_score: float,
    best_score: float,
    direction: Direction,
    tolerance: float,
) -> bool:
    """Whether `candidate_score` beats `best_score` by more than `tolerance`."""
    if direction == "lower":
        return candidate_score < best_score - tolerance
    return candidate_score > best_score + tolerance
