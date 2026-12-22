"""Scoring molecules: the table of a round, and `annotate` for a single molecule.

What to score, and what to do with it, is `chemsampler.search`'s.
"""

import dataclasses
import math
import os

import pandas as pd

from . import execution
from .models import _rdkit_scores
from .models.annotator import NEEDS_SEED, TanimotoAnnotator
from .models.spec import (
    AnnotatorDirection,
    AnnotatorSpec,
    Cutoff,
    Direction,
    has_cutoff,
)
from .utils.logging import logger
from .utils.similarity import tanimoto_to_seed

#: The column with each compound's highest similarity to any seed so far. A round's
#: table always has it, and a `TanimotoAnnotator` with this id fills the same one.
TANIMOTO = "tanimoto"

_RESERVED_COLUMNS = {
    "smiles",
    "seed",
    "source",
    "new",
    "cutoff_satisfied",
    "guardrails_satisfied",
    "nearest_seed",
    "tanimoto_to_seed",
    # compounds.csv
    "inchikey",
    "first_round",
    "pairs",
}


def name_seeds(seeds) -> dict[str, str]:
    """The seeds by id: `s0`, `s1`, ... in the order given."""
    return {f"s{k}": smiles for k, smiles in enumerate(seeds)}


def annotate(smiles: str, annotators: list[AnnotatorSpec], seeds=None) -> pd.DataFrame:
    """
    Score one molecule against a set of annotators.

    A fast, single-shot counterpart to `search`: no sampling, no rounds.
    Useful for checking a candidate seed's baseline, or spot-checking any
    molecule, before committing to samplers and a full run.

    Parameters
    ----------
    smiles : str
        SMILES of the molecule to score.
    annotators : list[AnnotatorSpec]
        At least one, with at most one primary. See `search` for the shared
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
    validate_annotators(annotators, need_primary=False)
    seeds = name_seeds([seeds] if isinstance(seeds, str) else seeds or [])
    annotators = against(annotators, seeds)
    values = {
        spec.annotator_id: found.get(smiles, float("nan"))
        for spec, found in zip(
            annotators,
            execution.current().map(
                lambda spec: spec.annotator.score([smiles]), annotators
            ),
        )
    }
    if tanimotos_of(annotators):
        values["nearest_seed"] = _nearest_seeds(seeds, [smiles])[smiles][1]
    row = {"smiles": smiles, "source": "input"}
    row |= values | _verdicts(values, annotators)
    return pd.DataFrame([row])


# --- the round tables ---------------------------------------------------------------


def table_columns(annotators: list[AnnotatorSpec]) -> list[str]:
    """The columns of a round's table, in order."""
    return ["smiles", "seed", "source", "new", *cell_columns(annotators)] + [
        "tanimoto_to_seed"
    ]


def cell_columns(annotators: list[AnnotatorSpec]) -> list[str]:
    """The columns that say how a molecule scored, whichever seed it came from."""
    columns = [spec.annotator_id for spec in annotators]
    if TANIMOTO not in columns:
        columns.append(TANIMOTO)
    return [*columns, "nearest_seed", "cutoff_satisfied", "guardrails_satisfied"]


def read_table(path, text_columns: tuple[str, ...]) -> pd.DataFrame:
    """
    A table `write_table` wrote, exactly as it was: every float to the last
    digit, and only empty cells as missing.
    """
    return pd.read_csv(
        path,
        float_precision="round_trip",
        keep_default_na=False,
        na_values=[""],
        dtype=dict.fromkeys(text_columns, str),
    )


def write_table(path, table: pd.DataFrame) -> None:
    """Write a table whole, then rename it: a killed run leaves no half file."""
    table.to_csv(f"{path}.partial", index=False)
    os.replace(f"{path}.partial", path)


def _verdicts(values: dict, annotators: list[AnnotatorSpec]) -> dict:
    """Whether a molecule's values meet the cutoffs.

    `cutoff_satisfied` is the primary's (NaN without a primary or a cutoff); the
    guard-rails decide `guardrails_satisfied`.
    """
    primary = primary_of(annotators)
    return {
        "cutoff_satisfied": (
            cutoff_satisfied(values[primary.annotator_id], primary)
            if primary is not None and has_cutoff(primary)
            else float("nan")
        ),
        "guardrails_satisfied": all(
            cutoff_satisfied(values[spec.annotator_id], spec)
            for spec in guards_of(annotators)
        ),
    }


def round_table(
    found: dict[str, dict[str, str]],
    seeds: dict[str, str],
    annotators: list[AnnotatorSpec],
    known: dict[str, dict] | None = None,
) -> pd.DataFrame:
    """
    Score a round's molecules and lay them out, seed by seed, best first.

    Parameters
    ----------
    found : dict[str, dict[str, str]]
        For each seed's id, its molecules and what proposed each (`source`).
    seeds : dict[str, str]
        The SMILES of all the seeds so far, those included: what `tanimoto`
        compares with.
    annotators : list[AnnotatorSpec]
        What scores them.
    known : dict[str, dict], optional
        The cells (`cell_columns`) of the molecules already scored. They are used
        again as they are, `tanimoto` too: it stays the similarity to the seeds
        there were when the molecule was first found. Those molecules' `new` is
        False.

    Returns
    -------
    pandas.DataFrame
        One row per seed and molecule. A molecule two seeds share is a row of
        each, scored once.
    """
    known = known or {}
    fresh: dict[str, list[str]] = {}
    taken = set(known)
    for seed, molecules in found.items():
        for smiles in molecules:
            if smiles not in taken:
                taken.add(smiles)
                fresh.setdefault(seed, []).append(smiles)
    cells = {**known, **_score(fresh, annotators, seeds)}
    rows = []
    for seed, molecules in found.items():
        to_seed = tanimoto_to_seed(seeds[seed], list(molecules))
        for smiles, source in molecules.items():
            rows.append(
                {
                    "smiles": smiles,
                    "seed": seed,
                    "source": source,
                    "new": smiles not in known,
                    **cells[smiles],
                    "tanimoto_to_seed": to_seed.get(smiles, float("nan")),
                }
            )
    table = pd.DataFrame(rows, columns=table_columns(annotators))
    return _sorted(table, primary_of(annotators), list(found))


def _score(
    molecules: dict[str, list[str]],
    annotators: list[AnnotatorSpec],
    seeds: dict[str, str],
) -> dict[str, dict]:
    """The cells of each molecule: one call per seed and annotator, side by side
    on a cluster."""
    annotators = against(annotators, seeds)
    pairs = [(seed, spec) for seed in molecules for spec in annotators]

    def score(pair):
        seed, spec = pair
        with execution.for_seed(seed):
            return spec.annotator.score(molecules[seed])

    scores = {
        (seed, spec.annotator_id): found
        for (seed, spec), found in zip(pairs, execution.current().map(score, pairs))
    }
    cells = {}
    for seed, smiles_list in molecules.items():
        nearest = _nearest_seeds(seeds, smiles_list)
        for smiles in smiles_list:
            values = {
                spec.annotator_id: scores[seed, spec.annotator_id].get(
                    smiles, float("nan")
                )
                for spec in annotators
            }
            values.setdefault(TANIMOTO, nearest[smiles][0])
            values["nearest_seed"] = nearest[smiles][1]
            cells[smiles] = values | _verdicts(values, annotators)
    return cells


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


# --- the annotators -------------------------------------------------------------------------


def _primaries(annotators: list[AnnotatorSpec]) -> list[AnnotatorSpec]:
    return [spec for spec in annotators if spec.priority == "primary"]


def primary_of(annotators: list[AnnotatorSpec]) -> AnnotatorSpec | None:
    """The one annotator a run optimizes, or None (only `annotate` allows none)."""
    primaries = _primaries(annotators)
    return primaries[0] if primaries else None


def guards_of(annotators: list[AnnotatorSpec]) -> list[AnnotatorSpec]:
    """The guard-rails: constraints every candidate must satisfy."""
    return [spec for spec in annotators if spec.priority == "guard-rail"]


def validate_annotators(
    annotators: list[AnnotatorSpec], need_primary: bool = True
) -> None:
    """Check the list-level invariants `search` depends on."""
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
    others = set(ids) - {spec.annotator_id for spec in tanimotos_of(annotators)}
    if TANIMOTO in others:
        raise ValueError(
            f"annotator_id {TANIMOTO!r} is only for a TanimotoAnnotator: every "
            "table has that column"
        )


def tanimotos_of(annotators: list[AnnotatorSpec]) -> list[AnnotatorSpec]:
    """Those that measure the similarity to the seeds."""
    return [s for s in annotators if isinstance(s.annotator, TanimotoAnnotator)]


def against(
    annotators: list[AnnotatorSpec], seeds: dict[str, str]
) -> list[AnnotatorSpec]:
    """The annotators, with every Tanimoto one comparing molecules to these seeds."""
    tanimotos = tanimotos_of(annotators)
    if tanimotos and not seeds:
        raise ValueError(NEEDS_SEED)
    return [
        dataclasses.replace(s, annotator=s.annotator.against(seeds))
        if s in tanimotos
        else s
        for s in annotators
    ]


def _nearest_seeds(seeds: dict[str, str], smiles_list: list[str]) -> dict[str, tuple]:
    """Each molecule's highest similarity to any seed, and that seed's id."""
    ids, nan = list(seeds), float("nan")  # NaN, as an empty cell reads back
    found = _rdkit_scores.nearest(list(seeds.values()), smiles_list)
    return {
        smiles: (nan, nan) if n is None else (n[0], ids[n[1]])
        for smiles, n in zip(smiles_list, found)
    }


def warn_if_pointless(primary: AnnotatorSpec) -> None:
    if tanimotos_of([primary]) and primary.direction == "higher":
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


def cutoff_satisfied(value: float, spec: AnnotatorSpec) -> bool:
    """`_value_satisfies` against one annotator's own cutoff/direction."""
    return _value_satisfies(value, spec.cutoff, spec.direction)


def improved(
    candidate_score: float,
    best_score: float,
    direction: Direction,
    tolerance: float,
) -> bool:
    """Whether `candidate_score` beats `best_score` by more than `tolerance`."""
    if direction == "lower":
        return candidate_score < best_score - tolerance
    return candidate_score > best_score + tolerance
