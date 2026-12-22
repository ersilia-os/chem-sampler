"""The search: rounds of sampling and scoring, and what each round runs next."""

import contextlib
import functools
import logging
import math
import os
from dataclasses import dataclass, field

import pandas as pd

from . import execution
from .models import _rdkit_scores
from .models._smiles import inchikey
from .models.sampler import Sampled, SamplerPool
from .models.spec import AnnotatorSpec, has_cutoff
from .optimize import (
    cell_columns,
    cutoff_satisfied,
    guards_of,
    improved,
    name_seeds,
    primary_of,
    read_table,
    round_table,
    table_columns,
    tanimotos_of,
    validate_annotators,
    warn_if_pointless,
    write_table,
)
from .pairs import Pair, to_repeat
from .settings import Settings
from .utils.logging import logger

#: What stops a run midway: Ctrl-C, or a model that fails. The rounds finished
#: before it travel on the exception, so the caller can still save them.
_STOPS = (KeyboardInterrupt, RuntimeError, ValueError)

_SUMMARY_COLUMNS = [
    "round",
    "seed",
    "smiles",
    "score",
    "is_new_best",
    "source",
    "new_seeds",
    "new_pairs",
    "repeated_pairs",
    "compounds",
    "new_compounds",
]
_PAIR_COLUMNS = [
    "round",
    "seed",
    "sampler",
    "attempt",
    "state",
    "compounds",
    "new_to_pair",
    "new_to_run",
    "passing",
    "rating",
    "seconds",
]
_SEED_COLUMNS = [
    "seed",
    "smiles",
    "inchikey",
    "score",
    "round",
    "from_seed",
    "from_sampler",
    "input",
]


@dataclass(frozen=True)
class Result:
    """
    What a search found, as tables (see `write_result` for their files).

    Parameters
    ----------
    summary : pandas.DataFrame
        One row per round: its best compound (`seed`, `smiles`, `score`,
        `source`; empty when none satisfied the guard-rails), whether it improved
        on the best so far (`is_new_best`), and how much the round ran and found.
        Round 0 is the best input.
    rounds : dict[int, pandas.DataFrame]
        Every round's table; round 0 is the inputs. One row per seed and
        compound, seed by seed, best first. Columns: `smiles`, `seed`, `source`
        (the samplers that proposed it, `a|b`), `new` (False when an earlier
        round had it already), one per annotator, `tanimoto` (the highest
        similarity to any seed there was when the compound was first found) and
        `nearest_seed` (that seed), `cutoff_satisfied`
        (the primary's; empty without a cutoff), `guardrails_satisfied` and
        `tanimoto_to_seed` (to the row's own seed).
    pairs : pandas.DataFrame
        One row per attempt of a seed-sampler pair: its `state` (`done`, `empty`
        or `failed`), how many `compounds` it gave, how many were `new_to_pair`
        and `new_to_run`, how many satisfied the guard-rails (`passing`), the
        pair's `rating` after it, and the model's run time in `seconds`.
    seeds : pandas.DataFrame
        One row per seed: its score, the `round` it was first sampled in (0 for
        the inputs), the seed and sampler it came from, and the `input` its
        lineage goes back to.
    compounds : pandas.DataFrame
        Every compound generated, once (by InChIKey), best first: its scores,
        `tanimoto_to_seed` (to the seed that first gave it), the `first_round`
        that found it, and the `pairs` that gave it (`s0-eos1bgt|s2-eos8nyg`).
    best : dict or None
        The best compound that satisfies the guard-rails: its `smiles`, `score`,
        and the `round`, `seed`, `source` and `input` it came from. None when no
        compound beats every input that satisfies them.
    stopped : str
        Why the search ended; empty when it was interrupted.
    """

    summary: pd.DataFrame
    rounds: dict[int, pd.DataFrame]
    pairs: pd.DataFrame
    seeds: pd.DataFrame
    compounds: pd.DataFrame
    best: dict | None = None
    stopped: str = ""


def search(
    samplers,
    annotators: list[AnnotatorSpec],
    seeds,
    *,
    settings: Settings | None = None,
    checkpoint: str | os.PathLike | None = None,
) -> Result:
    """
    Look for better compounds than the seeds, round by round.

    Round 0 scores the seeds given (the inputs). Round 1 runs every sampler on
    every input. Each later round runs every sampler on the new seeds, the best
    compounds of the whole run that were never a seed, and runs again the
    seed-sampler pairs that have given the best compounds (see
    `pairs.to_repeat`). What they propose is scored by every annotator.

    Exactly one annotator is *primary*: the one optimized. Every other one is a
    *guard-rail*, a hard constraint: a compound that does not satisfy it never
    becomes a seed, never counts for its pair's rating and never is the best. A
    compound an annotator cannot score keeps an empty value and never satisfies
    it. Compounds are told apart by InChIKey: one that is any of the seeds, given
    or new, is dropped, and one already scored is not scored again.

    The run stops at the end of the round in which a generated compound that
    satisfies the guard-rails meets the primary's cutoff (one that is NaN or
    infinite is never met); after `settings.n_rounds`; after
    `settings.max_stale_rounds` in a row without improvement; or when there is
    nothing left to run.

    Parameters
    ----------
    samplers : object or list of objects
        What proposes compounds: one or more objects with a `model_id` and a
        `sample(smiles) -> list[str]` method (e.g. `HubSampler`). One whose
        `repeatable` is False is run once per seed.
    annotators : list[AnnotatorSpec]
        Exactly one primary; the rest are guard-rails. A `TanimotoAnnotator`
        compares compounds with all the seeds so far: the inputs, those of
        earlier rounds and those of the round. As a guard-rail it is checked
        again when a round's new seeds are chosen, against the seeds that joined
        since and the ones just chosen.
    seeds : str or list[str]
        SMILES of the inputs. They are named `s0`, `s1`, ... in order, and later
        seeds go on from there. One the primary cannot score is left out.
    settings : Settings, optional
        How far to go and how much to run per round.
    checkpoint : str or path-like, optional
        A folder where each round is saved as soon as it is done, and from which
        rounds already there are read back instead of being run again. A run
        stopped midway, even killed, continues where it stopped when called again
        with the same arguments and folder (see Notes).

    Returns
    -------
    Result

    Raises
    ------
    ValueError
        If there is no sampler or no seed, two seeds have the same InChIKey, the
        annotators are not valid, the primary can score none of the seeds, or
        `checkpoint` holds rounds of a run with other arguments.
    RuntimeError
        If an annotator fails, or every sampler call of a round does. A sampler
        call that fails on its own is reported and skipped.

    Notes
    -----
    A run stopped midway by Ctrl-C (`KeyboardInterrupt`) or an error re-raises
    that exception with the `Result` of the rounds finished before it as
    `partial`. It is absent when no round finished.

    With `checkpoint`, every table is written after each round, and the round's own
    `round<n>.csv` last: it marks the round as done. What to run next is worked out
    from `pairs.csv` and the rounds' tables alone, so rounds read back lead to exactly the state the
    first call reached. The round that was interrupted is run again whole.
    """
    if not isinstance(samplers, (list, tuple)):
        samplers = [] if samplers is None else [samplers]
    if not samplers:
        raise ValueError("give at least one sampler")
    inputs = name_seeds([seeds] if isinstance(seeds, str) else seeds or [])
    if not inputs:
        raise ValueError("give at least one seed")
    _check_different(inputs)
    validate_annotators(annotators)
    warn_if_pointless(primary_of(annotators))
    settings = settings or Settings()
    state = _State(SamplerPool(list(samplers)), annotators, settings)
    saved = _Saved(checkpoint, annotators)

    partial, stopped = None, ""
    try:
        table = saved.round(0)
        if table is None:
            table = _score_inputs(inputs, annotators)
            state.start(table)
            saved.write(0, table, state)
        else:
            logger.detail("Round 0: the seeds' scores, from round0.csv")
            state.start(table, say=False)
        partial = state.result()
        if not state.seeds_to_run(1):
            raise ValueError(
                f"{state.primary.annotator_id!r} could not score any of the seeds: "
                "nothing to improve on"
            )
        for number in range(1, settings.n_rounds + 1):
            plan = state.plan(number)
            if not plan:
                stopped = "there is nothing left to run"
                break
            table, attempts = saved.round(number), saved.attempts(number)
            if table is None:
                table, attempts = _run_round(state, plan, number)
                state.take(number, table, attempts)
                saved.write(number, table, state)
            else:
                _check_same(plan, attempts, number, saved)
                logger.detail(f"Round {number}: from round{number}.csv")
                state.take(number, table, attempts, say=False)
            partial = state.result()
            stopped = state.why_stop(number)
            if stopped:
                break
    except _STOPS as error:
        if partial is not None:
            error.partial = partial
        raise
    return state.result(stopped)


def write_result(result: Result, output_dir) -> None:
    """
    Write a search's tables: `summary.csv`, `pairs.csv`, `seeds.csv`,
    `compounds.csv` and one `round<n>.csv` per round.

    Parameters
    ----------
    result : Result
        What `search` returned (or left as `partial` on an exception).
    output_dir : str or path-like
        Made (with its parents) if missing. Files of the same name are
        overwritten; any other files already there are left alone.
    """
    os.makedirs(output_dir, exist_ok=True)
    tables = {
        "summary": result.summary,
        "pairs": result.pairs,
        "seeds": result.seeds,
        "compounds": result.compounds,
        **{f"round{number}": table for number, table in result.rounds.items()},
    }
    for name, table in tables.items():
        write_table(os.path.join(output_dir, f"{name}.csv"), table)


# --- compounds and seeds ------------------------------------------------------------


@functools.lru_cache(maxsize=1_000_000)
def _identity(smiles: str) -> str:
    """What tells a compound apart: its InChIKey, or the SMILES if it has none."""
    return inchikey(smiles) or smiles


def _check_different(seeds: dict[str, str]) -> None:
    by_key: dict[str, str] = {}
    for seed, smiles in seeds.items():
        key = _identity(smiles)
        if key in by_key:
            raise ValueError(
                f"seeds {by_key[key]} and {seed} are the same molecule (InChIKey {key})"
            )
        by_key[key] = seed


@dataclass
class _Seed:
    id: str
    smiles: str
    key: str
    score: float
    round: int  # the first round that samples it; 0 for an input
    from_seed: str | None
    from_sampler: str | None
    input: str


@dataclass
class _Compound:
    smiles: str
    key: str
    cells: dict  # its columns that do not depend on a seed (see `cell_columns`)
    score: float
    passes: bool  # scored by the primary, and satisfies every guard-rail
    round: int
    seed: str
    source: str
    to_seed: float  # its similarity to `seed`
    pairs: dict[str, None] = field(default_factory=dict)


@dataclass(frozen=True)
class _Plan:
    """What a round runs: its new seeds, and the pairs run again."""

    new_seeds: list[_Seed]
    new: list[tuple[str, str]]
    repeated: list[tuple[str, str]]

    @property
    def pairs(self) -> list[tuple[str, str]]:
        return self.new + self.repeated

    def __bool__(self) -> bool:
        return bool(self.pairs)


class _State:
    """
    Everything the search knows, worked out from the rounds' tables alone.

    `take` is the only way in, for a round just run and for one read back, so
    both lead to the same choices.
    """

    def __init__(
        self, pool: SamplerPool, annotators: list[AnnotatorSpec], settings: Settings
    ):
        self.pool = pool
        self.annotators = annotators
        self.primary = primary_of(annotators)
        self.settings = settings
        self.seeds: dict[str, _Seed] = {}
        self.compounds: dict[str, _Compound] = {}
        self.pairs: dict[tuple[str, str], Pair] = {}
        self.tables: dict[int, pd.DataFrame] = {}
        self._attempts: list[dict] = []
        self._summary: list[dict] = []
        self._plan: _Plan | None = None
        #: The score the next round has to beat; None until one satisfies the
        #: guard-rails.
        self._best: float | None = None
        self._stale = 0

    # --- taking in a round ---

    def start(self, table: pd.DataFrame, say: bool = True) -> None:
        """Round 0's table: the inputs, scored. `say` it, unless it was read back."""
        self.tables[0] = table
        rows = table.to_dict("records")
        for row in rows:
            seed, score = row["seed"], row[self.primary.annotator_id]
            self.seeds[seed] = _Seed(
                seed,
                row["smiles"],
                _identity(row["smiles"]),
                score,
                round=0,
                from_seed=None,
                from_sampler=None,
                input=seed,
            )
            if say:
                self._say_input(row, score)
        passing = [row for row in rows if self._passes(row)]
        scored = [r for r in rows if not math.isnan(r[self.primary.annotator_id])]
        best = self._first(passing or scored)
        if best is not None and passing:
            self._best = best[self.primary.annotator_id]
        self._summary.append(
            self._summary_row(0, best, bool(passing), (0, 0, 0), len(rows), len(rows))
        )

    def take(
        self,
        number: int,
        table: pd.DataFrame,
        attempts: list[dict],
        say: bool = True,
    ) -> None:
        """A round's table, and the attempts (seed, sampler, state) that gave it."""
        plan = self._plan
        self.tables[number] = table
        for seed in plan.new_seeds:
            self.seeds[seed.id] = seed
        rows = table.to_dict("records")
        given: dict[tuple[str, str], list[tuple[str, bool]]] = {}
        for row in rows:
            key = _identity(row["smiles"])
            compound = self.compounds.get(key)
            if compound is None:
                compound = self.compounds[key] = _Compound(
                    row["smiles"],
                    key,
                    {c: row[c] for c in cell_columns(self.annotators)},
                    row[self.primary.annotator_id],
                    self._passes(row),
                    number,
                    row["seed"],
                    row["source"],
                    row["tanimoto_to_seed"],
                )
            for sampler in row["source"].split("|"):
                compound.pairs[f"{row['seed']}-{sampler}"] = None
                given.setdefault((row["seed"], sampler), []).append(
                    (key, bool(row["new"]))
                )
        for attempt in attempts:
            self._take_attempt(number, attempt, given)

        best = self._first([row for row in rows if self._passes(row)])
        before, better = self._best, False
        if best is not None:
            score = best[self.primary.annotator_id]
            better = before is None or improved(
                score, before, self.primary.direction, self.settings.tolerance
            )
            if better:
                self._best = score
        self._stale = 0 if better else self._stale + 1
        unique = {_identity(row["smiles"]): row["new"] for row in rows}
        self._summary.append(
            self._summary_row(
                number,
                best,
                better,
                (len(plan.new_seeds), len(plan.new), len(plan.repeated)),
                len(unique),
                sum(bool(new) for new in unique.values()),
            )
        )
        if say:
            self._say_round(before)

    def _take_attempt(self, number: int, attempt: dict, given: dict) -> None:
        """Add an attempt to its pair, and its line to `pairs.csv`."""
        where = (attempt["seed"], attempt["sampler"])
        if where not in self.pairs:
            repeatable = getattr(self.pool.samplers[where[1]], "repeatable", True)
            self.pairs[where] = Pair(*where, repeatable=repeatable)
        pair = self.pairs[where]
        found = given.get(where, [])
        keys = [key for key, _ in found]
        scores = {
            key: self.compounds[key].score for key in keys if self.compounds[key].passes
        }
        if attempt["state"] == "failed":
            pair.fail()
            new = 0
        else:
            new = pair.take(keys, scores)
        rating = pair.rating(self.settings.top_compounds, self.primary.direction)
        self._attempts.append(
            {
                "round": number,
                "seed": pair.seed,
                "sampler": pair.sampler,
                "attempt": pair.attempts,
                "state": attempt["state"],
                "compounds": len(keys),
                "new_to_pair": new,
                "new_to_run": sum(is_new for _, is_new in found),
                "passing": len(scores),
                "rating": float("nan") if rating is None else rating,
                "seconds": attempt["seconds"],
            }
        )

    # --- what to do next ---

    def seeds_to_run(self, number: int) -> list[_Seed]:
        """The seeds that enter in this round: the inputs, then the best compounds."""
        if number == 1:
            return [s for s in self.seeds.values() if not math.isnan(s.score)]
        used = {seed.key for seed in self.seeds.values()}
        sign = -1 if self.primary.direction == "higher" else 1
        ranked = sorted(
            (c for c in self.compounds.values() if c.passes and c.key not in used),
            key=lambda c: sign * c.score,
        )
        guards = [s for s in guards_of(self.annotators) if tanimotos_of([s])]
        taken, chosen = [seed.smiles for seed in self.seeds.values()], []
        for compound in ranked:
            if len(chosen) >= self.settings.new_seeds:
                break
            if guards:  # seeds have joined since the compound was found
                [(closest, _)] = _rdkit_scores.nearest(taken, [compound.smiles])
                if not all(cutoff_satisfied(closest, spec) for spec in guards):
                    continue
            taken.append(compound.smiles)
            chosen.append(
                _Seed(
                    f"s{len(self.seeds) + len(chosen)}",
                    compound.smiles,
                    compound.key,
                    compound.score,
                    round=number,
                    from_seed=compound.seed,
                    from_sampler=compound.source,
                    input=self.seeds[compound.seed].input,
                )
            )
        return chosen

    def plan(self, number: int) -> _Plan:
        """What this round runs, from what the rounds before it gave."""
        seeds = self.seeds_to_run(number)
        again = to_repeat(self.pairs.values(), self.settings, self.primary.direction)
        self._plan = _Plan(
            new_seeds=seeds,
            new=[
                (seed.id, sampler) for seed in seeds for sampler in self.pool.samplers
            ],
            repeated=[(pair.seed, pair.sampler) for pair in again],
        )
        return self._plan

    def why_stop(self, number: int) -> str:
        """Why the run ends with this round; empty when it goes on."""
        best = self._summary[-1]["score"]
        # an infinite cutoff, like none (NaN), never stops a run
        if (
            has_cutoff(self.primary)
            and math.isfinite(self.primary.cutoff)
            and cutoff_satisfied(best, self.primary)
        ):
            return f"a compound meets the cutoff ({self.primary.cutoff:g})"
        if number >= self.settings.n_rounds:
            return f"it reached its {self.settings.n_rounds} round(s)"
        if 0 < self.settings.max_stale_rounds <= self._stale:
            return f"{self._stale} round(s) in a row brought no improvement"
        return ""

    # --- what it reports ---

    def result(self, stopped: str = "") -> Result:
        """The tables of the rounds taken in so far."""
        columns = cell_columns(self.annotators)
        sign = -1 if self.primary.direction == "higher" else 1

        def rank(c: _Compound):  # those that pass, then the others, then unscored
            if math.isnan(c.score):
                return 2, 0.0
            return (0 if c.passes else 1), sign * c.score

        ranked = sorted(self.compounds.values(), key=rank)
        return Result(
            summary=pd.DataFrame(self._summary, columns=_SUMMARY_COLUMNS),
            rounds=dict(self.tables),
            pairs=pd.DataFrame(self._attempts, columns=_PAIR_COLUMNS),
            seeds=pd.DataFrame(
                [
                    {
                        "seed": s.id,
                        **{
                            k: getattr(s, k)
                            for k in _SEED_COLUMNS[1:]
                            if k != "inchikey"
                        },
                        "inchikey": inchikey(s.smiles),
                    }
                    for s in self.seeds.values()
                ],
                columns=_SEED_COLUMNS,
            ),
            compounds=pd.DataFrame(
                [
                    {
                        "smiles": c.smiles,
                        "inchikey": None if c.key == c.smiles else c.key,
                        **c.cells,
                        "tanimoto_to_seed": c.to_seed,
                        "first_round": c.round,
                        "pairs": "|".join(c.pairs),
                    }
                    for c in ranked
                ],
                columns=[
                    "smiles",
                    "inchikey",
                    *columns,
                    "tanimoto_to_seed",
                    "first_round",
                    "pairs",
                ],
            ),
            best=self._winner(ranked),
            stopped=stopped,
        )

    def _winner(self, ranked: list[_Compound]) -> dict | None:
        """The best compound of all, if it beats the inputs (see `Result`)."""
        if not ranked or not ranked[0].passes:
            return None
        best, aid = ranked[0], self.primary.annotator_id
        inputs = [r for r in self.tables[0].to_dict("records") if self._passes(r)]
        reference = self._first(inputs)
        if reference is not None and not improved(
            best.score, reference[aid], self.primary.direction, 0.0
        ):
            return None
        return {
            "smiles": best.smiles,
            "score": best.score,
            "round": best.round,
            "seed": best.seed,
            "source": best.source,
            "input": self.seeds[best.seed].input,
        }

    def _passes(self, row: dict) -> bool:
        scored = not math.isnan(row[self.primary.annotator_id])
        return scored and bool(row["guardrails_satisfied"])

    def _first(self, rows: list[dict]) -> dict | None:
        """The best row by the primary: the first of equals."""
        if not rows:
            return None
        pick = max if self.primary.direction == "higher" else min
        return pick(rows, key=lambda row: row[self.primary.annotator_id])

    def _summary_row(self, number, best, better, ran, compounds, new) -> dict:
        best = best or {}
        return {
            "round": number,
            "seed": best.get("seed"),
            "smiles": best.get("smiles"),
            "score": best.get(self.primary.annotator_id, float("nan")),
            "is_new_best": better,
            "source": best.get("source"),
            "new_seeds": ran[0],
            "new_pairs": ran[1],
            "repeated_pairs": ran[2],
            "compounds": compounds,
            "new_compounds": new,
        }

    def _say_input(self, row: dict, score: float) -> None:
        where = f"Round 0, {row['seed']}"
        if math.isnan(score):
            logger.warning(
                f"{where}: {self.primary.annotator_id} could not score "
                f"{row['smiles']}; this seed is left out of the next rounds"
            )
            return
        logger.info(f"{where}: score {score:.4g}")
        failing = [
            spec.annotator_id
            for spec in _guards_of_inputs(self.annotators)
            if not cutoff_satisfied(row[spec.annotator_id], spec)
        ]
        if failing:
            logger.warning(
                f"{where}: the seed does not satisfy the guard-rail(s) "
                f"{', '.join(failing)}; its candidates must."
            )

    def _say_round(self, before: float | None) -> None:
        """One line on how the round went."""
        row = self._summary[-1]
        counts = f"{row['compounds']} compounds, {row['new_compounds']} new"
        where = f"Round {row['round']}"
        if row["smiles"] is None:
            logger.warning(
                f"{where}: no compound satisfies the guard-rails; {counts}"
                if row["compounds"]
                else f"{where}: no compounds"
            )
            return
        best = f"best {row['score']:.4g} from {row['seed']} ({row['source']})"
        if row["is_new_best"]:
            was = "" if before is None else f", improved from {before:.4g}"
            logger.success(f"{where}: {best}{was}; {counts}")
        else:
            logger.info(f"{where}: {best}, no improvement on {before:.4g}; {counts}")


# --- running a round -------------------------------------------------------------------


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


def _score_inputs(
    inputs: dict[str, str], annotators: list[AnnotatorSpec]
) -> pd.DataFrame:
    """
    Round 0: the inputs themselves, scored. The similarity to the seeds is no
    guard-rail for them: each is a seed, and 1.0 similar to itself.
    """
    found = {seed: {smiles: "input"} for seed, smiles in inputs.items()}
    with _hushed(logging.WARNING), execution.stage("Round 0 · annotation"):
        table = round_table(found, inputs, annotators)
    guards = _guards_of_inputs(annotators)
    table["guardrails_satisfied"] = [
        all(cutoff_satisfied(row[spec.annotator_id], spec) for spec in guards)
        for row in table.to_dict("records")
    ]
    return table


def _guards_of_inputs(annotators: list[AnnotatorSpec]) -> list[AnnotatorSpec]:
    return [spec for spec in guards_of(annotators) if not tanimotos_of([spec])]


def _run_round(
    state: _State, plan: _Plan, number: int
) -> tuple[pd.DataFrame, list[dict]]:
    """Run a round's pairs and score what they give: its table and its attempts."""
    samplers = len(state.pool.samplers)
    logger.detail(
        f"Round {number}: {len(plan.new) // samplers} new seed(s) x {samplers} "
        f"sampler(s) + {len(plan.repeated)} repeated pair(s) = {len(plan.pairs)} job(s)"
    )
    seeds = {**state.seeds, **{seed.id: seed for seed in plan.new_seeds}}
    calls = [(seed, seeds[seed].smiles, sampler) for seed, sampler in plan.pairs]
    with _hushed(logging.ERROR), execution.stage(f"Round {number} · sampling"):
        sampled = state.pool.sample(calls)
    failed = [s for s in sampled if s.error is not None]
    if len(failed) == len(sampled):
        raise RuntimeError(
            f"every sampler call of round {number} failed; the first one:\n"
            f"{failed[0].error}"
        )
    for s in failed:
        logger.warning(
            f"Round {number}: {s.sampler} on {s.seed} failed and is skipped: {s.error}"
        )

    found = _merge(state, seeds, sampled, number)
    known = {c.smiles: c.cells for c in state.compounds.values()}
    with _hushed(logging.WARNING), execution.stage(f"Round {number} · annotation"):
        table = round_table(
            found, {k: s.smiles for k, s in seeds.items()}, state.annotators, known
        )
    attempts = [
        {
            "seed": s.seed,
            "sampler": s.sampler,
            "state": "failed" if s.error else "done" if s.smiles else "empty",
            "seconds": float("nan") if s.seconds is None else round(s.seconds, 1),
        }
        for s in sampled
    ]
    return table, attempts


def _merge(
    state: _State, seeds: dict[str, _Seed], sampled: list[Sampled], number: int
) -> dict[str, dict[str, str]]:
    """
    Each seed's compounds and the samplers that proposed them, without those that
    are a seed. A compound is written the way it was the first time.
    """
    taken = {seed.key for seed in seeds.values()}
    written = {key: c.smiles for key, c in state.compounds.items()}
    models: dict[str, dict[str, list[str]]] = {seed: {} for seed in seeds}
    dropped = set()
    for s in sampled:
        for smiles in s.smiles:
            key = _identity(smiles)
            if key in taken:
                dropped.add(key)
                continue
            samplers = models[s.seed].setdefault(written.setdefault(key, smiles), [])
            if s.sampler not in samplers:
                samplers.append(s.sampler)
    if dropped:
        logger.detail(
            f"Round {number}: {len(dropped)} compound(s) dropped, the same molecule "
            "as a seed (InChIKey)"
        )
    return {
        seed: {smiles: "|".join(samplers) for smiles, samplers in found.items()}
        for seed, found in models.items()
        if found
    }


# --- the rounds saved in the run's folder ----------------------------------------------


class _Saved:
    """The finished rounds in `checkpoint`, if there is one."""

    def __init__(self, checkpoint, annotators: list[AnnotatorSpec]):
        self.folder = checkpoint
        self._columns = table_columns(annotators)
        self._attempts: pd.DataFrame | None = None

    def _path(self, name: str) -> str:
        return os.path.join(self.folder, name)

    def round(self, number: int) -> pd.DataFrame | None:
        """The table of a finished round, or None."""
        if self.folder is None or not os.path.isfile(self._path(f"round{number}.csv")):
            return None
        path = self._path(f"round{number}.csv")
        table = read_table(path, ("smiles", "seed", "source", "nearest_seed"))
        if list(table.columns) != self._columns:
            raise ValueError(
                f"{path} was not made by this run's annotators and options: it has "
                f"columns {list(table.columns)}, this run makes {self._columns}"
            )
        return table

    def attempts(self, number: int) -> list[dict]:
        """The attempts of a finished round (`pairs.csv`)."""
        if self.folder is None or not os.path.isfile(self._path("pairs.csv")):
            return []
        if self._attempts is None:
            self._attempts = read_table(
                self._path("pairs.csv"), ("seed", "sampler", "state")
            )
        rows = self._attempts[self._attempts["round"] == number]
        return rows[["seed", "sampler", "state", "seconds"]].to_dict("records")

    def write(self, number: int, table: pd.DataFrame, state: _State) -> None:
        """Save a round: the table comes last, since it marks the round as done."""
        if self.folder is None:
            return
        os.makedirs(self.folder, exist_ok=True)
        result = state.result()
        if number:
            write_table(self._path("pairs.csv"), result.pairs)
            write_table(self._path("compounds.csv"), result.compounds)
            write_table(self._path("summary.csv"), result.summary)
        write_table(self._path("seeds.csv"), result.seeds)
        write_table(self._path(f"round{number}.csv"), table)


def _check_same(plan: _Plan, attempts: list[dict], number: int, saved: _Saved) -> None:
    """The pairs a saved round ran must be the ones this run would have run."""
    ran = [(a["seed"], a["sampler"]) for a in attempts]
    if ran != plan.pairs:
        raise ValueError(
            f"round {number} in {saved.folder} ran other seed-sampler pairs than this "
            "run's options lead to: it cannot be continued with them"
        )
