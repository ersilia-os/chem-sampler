import math

import pandas as pd
import pytest

from chemsampler.models.annotator import TanimotoAnnotator
from chemsampler.models.spec import AnnotatorSpec
from chemsampler.optimize import annotate


class StubAnnotator:
    """Scores SMILES by a fixed lookup table, dropping SMILES it has no entry for."""

    def __init__(self, scores):
        self._scores = scores

    def score(self, smiles_list):
        return {smi: self._scores[smi] for smi in smiles_list if smi in self._scores}


def _guard(scores, cutoff, direction="higher", annotator_id="guard"):
    return AnnotatorSpec(
        annotator_id,
        StubAnnotator(scores),
        cutoff=cutoff,
        direction=direction,
        priority="guard-rail",
    )


PRIMARY_SCORES = {"CCO": 1.0, "CCC": 2.0, "CCN": 3.0}
GUARD_SCORES = {"CCO": 1.0, "CCC": 1.0, "CCN": 0.0}


def test_a_tanimoto_annotator_requires_a_seed():
    annotators = [AnnotatorSpec("tanimoto", TanimotoAnnotator(), 0.2, "lower")]

    with pytest.raises(ValueError, match="tanimoto compares molecules with the seeds"):
        annotate("CCO", annotators)


def test_a_guard_rail_needs_a_cutoff():
    with pytest.raises(ValueError, match="a guard-rail needs a cutoff"):
        AnnotatorSpec(
            "g", StubAnnotator({}), float("nan"), "higher", priority="guard-rail"
        )


def test_annotate_scores_one_smiles_and_reports_the_primary_cutoff():
    annotators = [
        AnnotatorSpec(
            "score", StubAnnotator({"CCO": 1.0}), cutoff=0.0, direction="higher"
        ),
        AnnotatorSpec(
            "missing", StubAnnotator({}), 0.0, "higher", priority="guard-rail"
        ),
    ]

    result = annotate("CCO", annotators)

    assert len(result) == 1
    row = result.iloc[0]
    assert row["smiles"] == "CCO" and row["seed"] is None
    assert row["score"] == 1.0
    assert math.isnan(row["missing"])
    assert row["cutoff_satisfied"] == True
    assert not row["guardrails_satisfied"]  # a missing score never satisfies one
    assert "tanimoto_to_seed" not in result.columns


def test_annotate_rejects_empty_annotators():
    with pytest.raises(ValueError, match="empty"):
        annotate("CCO", [])


def test_annotate_accepts_guard_rails_alone_and_reports_them():
    result = annotate("CCO", [_guard({"CCO": 1.0}, cutoff=0.5)])

    row = result.iloc[0]
    assert pd.isna(row["cutoff_satisfied"])  # no primary to judge
    assert row["guardrails_satisfied"]


def test_annotate_takes_one_primary_at_most():
    two = [
        AnnotatorSpec("a", StubAnnotator({}), 0.0, "higher"),
        AnnotatorSpec("b", StubAnnotator({}), 0.0, "higher"),
    ]

    with pytest.raises(ValueError, match="one primary annotator only"):
        annotate("CCO", two)


def test_a_range_is_met_inside_it_and_never_by_a_missing_value():
    guard = _guard({"CCC": 5.0, "CCN": 9.0}, cutoff=(4.0, 6.0), direction="range")

    met = {
        smiles: bool(annotate(smiles, [guard])["guardrails_satisfied"][0])
        for smiles in ("CCC", "CCN", "CCCC")
    }

    assert met == {"CCC": True, "CCN": False, "CCCC": False}
