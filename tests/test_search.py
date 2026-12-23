import dataclasses
import math

import pandas as pd
import pytest

from chemsampler import execution
from chemsampler.hub.client import ModelFailed
from chemsampler.models.annotator import TanimotoAnnotator
from chemsampler.models.spec import AnnotatorSpec
from chemsampler.search import search, write_result
from chemsampler.settings import Settings
from chemsampler.utils.logging import logger


class Sampler:
    """
    Proposes what a table gives for each molecule: one list per attempt (the last
    one again after that), or an error to raise. Records what it was asked.
    """

    def __init__(self, table, model_id="gen", repeatable=True):
        self.model_id = model_id
        self.repeatable = repeatable
        self.asked = []
        self._table = table

    def sample(self, smiles):
        done = self.asked.count(smiles)
        self.asked.append(smiles)
        attempts = self._table.get(smiles, [[]])
        given = attempts[min(done, len(attempts) - 1)]
        if isinstance(given, BaseException):
            raise given
        return list(given)


class Scores:
    """Scores by a table; a molecule it does not have cannot be scored."""

    def __init__(self, scores):
        self._scores = scores
        self.asked = []

    def score(self, smiles_list):
        self.asked += smiles_list
        return {s: self._scores[s] for s in smiles_list if s in self._scores}


NO_CUTOFF = float("nan")


def _primary(scores, cutoff=NO_CUTOFF, direction="higher"):
    return AnnotatorSpec("score", Scores(scores), cutoff, direction)


def _guard(scores, cutoff, direction="higher", annotator_id="guard"):
    return AnnotatorSpec(
        annotator_id, Scores(scores), cutoff, direction, priority="guard-rail"
    )


def _tanimoto(cutoff, direction):
    return AnnotatorSpec(
        "tanimoto", TanimotoAnnotator(), cutoff, direction, priority="guard-rail"
    )


def _search(samplers, annotators, seeds="CCO", checkpoint=None, **settings):
    if isinstance(annotators, dict):
        annotators = [_primary(annotators)]
    return search(
        samplers,
        annotators,
        seeds,
        settings=Settings(**settings),
        checkpoint=checkpoint,
    )


def _ran(result, number):
    """The pairs a round ran: `s0-gen`."""
    pairs = result.pairs[result.pairs["round"] == number]
    return (pairs["seed"] + "-" + pairs["sampler"]).tolist()


@pytest.fixture
def verbose_logger():
    previous = logger._quiet_mode
    logger.set_quiet_mode(False)
    yield
    logger.set_quiet_mode(previous)


# --- what a round runs ------------------------------------------------------------


def test_the_best_compounds_of_the_whole_run_become_seeds():
    # round 1 gives four; the best two enter in round 2, and in round 3 one that
    # had to wait, since round 2 found only one better
    table = {
        "CCO": [["CCC", "CCN", "CCF", "CCCl"]],
        "CCF": [["CCBr"]],
        "CCCl": [["C"]],
    }
    scores = {"CCO": 0, "CCC": 1, "CCN": 2, "CCF": 3, "CCCl": 4, "CCBr": 5, "C": 0.5}
    gen = Sampler(table, repeatable=False)

    result = _search(gen, scores, n_rounds=3, new_seeds=2)

    assert gen.asked == ["CCO", "CCCl", "CCF", "CCBr", "CCN"]
    seeds = result.seeds.set_index("seed")
    assert seeds["smiles"].tolist() == ["CCO", "CCCl", "CCF", "CCBr", "CCN"]
    assert seeds.index.tolist() == ["s0", "s1", "s2", "s3", "s4"]
    assert seeds["round"].tolist() == [0, 2, 2, 3, 3]
    assert seeds["from_seed"].tolist()[1:] == ["s0", "s0", "s2", "s0"]
    assert set(seeds["input"]) == {"s0"}


def test_new_seeds_are_counted_over_all_inputs_and_know_their_input():
    table = {"CCO": [["CCC", "CCN"]], "CO": [["CCF", "CCCl"]]}
    scores = {"CCO": 0, "CO": 0, "CCC": 1, "CCN": 2, "CCF": 3, "CCCl": 4}

    result = _search(Sampler(table), scores, ["CCO", "CO"], n_rounds=2, new_seeds=3)

    new = result.seeds[result.seeds["round"] == 2]
    assert new["smiles"].tolist() == ["CCCl", "CCF", "CCN"]
    assert new["input"].tolist() == ["s1", "s1", "s0"]


def test_new_seeds_go_to_every_sampler_and_the_best_pairs_run_again():
    a = Sampler({"CCO": [["CCC"], ["CCCC"]], "CO": [["CCN"], ["CCCN"]]}, "a")
    b = Sampler({"CCO": [["CCF"], ["CCCF"]]}, "b")
    lib = Sampler({"CCO": [["CCS"]]}, "lib", repeatable=False)
    scores = {"CCO": 0, "CO": 0, "CCC": 1, "CCN": 2, "CCF": 3, "CCS": 9}

    result = _search(
        [a, b, lib], scores, ["CCO", "CO"], n_rounds=2, new_seeds=1, max_pairs=2
    )

    assert _ran(result, 1) == ["s0-a", "s0-b", "s0-lib", "s1-a", "s1-b", "s1-lib"]
    # s2 is CCS. lib, the best pair, is not repeatable; s1-b gave nothing
    assert _ran(result, 2) == ["s2-a", "s2-b", "s2-lib", "s0-b", "s1-a"]
    row = result.summary.iloc[2]
    assert (row["new_seeds"], row["new_pairs"], row["repeated_pairs"]) == (1, 3, 2)


def test_a_pair_that_repeats_itself_or_was_run_enough_is_not_run_again():
    varied = Sampler({"CCO": [["CCC"], ["CCN"], ["CCF"], ["CCS"]]}, "varied")
    same = Sampler({"CCO": [["CCCl"]]}, "same")
    scores = dict.fromkeys(["CCO", "CCC", "CCN", "CCF", "CCS", "CCCl"], 1.0)

    result = _search(
        [varied, same], scores, n_rounds=9, new_seeds=0, max_attempts=3,
        max_stale_rounds=0,
    )  # fmt: skip

    assert [_ran(result, n) for n in (1, 2, 3)] == [
        ["s0-varied", "s0-same"],
        ["s0-varied", "s0-same"],
        ["s0-varied"],
    ]
    assert len(result.rounds) == 4  # nothing left for round 4
    assert result.stopped == "there is nothing left to run"
    assert result.pairs["new_to_pair"].tolist() == [1, 1, 1, 0, 1]


def test_a_tanimoto_guard_rail_also_counts_the_seeds_just_picked():
    # alkylbenzenes: all unlike the input, much alike among them; pyridine is not
    chains = ["CCCCCCc1ccccc1", "CCCCCCCc1ccccc1", "CCCCCCCCc1ccccc1"]
    table = {"CCO": [[*chains, "c1ccncc1"]]}
    scores = {"CCO": 0, **dict(zip(chains, (9, 8, 7))), "c1ccncc1": 1}

    def run(cutoff, direction):
        annotators = [_primary(scores), _tanimoto(cutoff, direction)]
        result = _search(Sampler(table), annotators, n_rounds=2, new_seeds=2)
        return result.seeds["smiles"].tolist()[1:], result

    assert run(1.0, "lower")[0] == chains[:2]
    seeds, result = run(0.5, "lower")
    assert seeds == [chains[0], "c1ccncc1"]
    # those left out as seeds still pass: they did when they were found
    assert result.compounds["guardrails_satisfied"].all()
    assert run((0.0, 0.5), "range")[0] == [chains[0], "c1ccncc1"]
    assert run(0.5, "higher")[0] == []


def test_a_tanimoto_guard_rail_compares_with_the_seeds_of_earlier_rounds():
    # in round 2, the near copy of s1 fails a low limit and passes a high one
    near, far = "CCCCCCCc1ccccc1", "c1ccncc1"
    table = {"CCO": [["CCCCCCc1ccccc1"]], "CCCCCCc1ccccc1": [[near, far]]}
    scores = {"CCO": 0, "CCCCCCc1ccccc1": 1, near: 3, far: 2}

    def passing(cutoff, direction):
        annotators = [_primary(scores), _tanimoto(cutoff, direction)]
        result = _search(Sampler(table), annotators, n_rounds=2)
        found = result.rounds[2].set_index("smiles")
        return found.index[found["guardrails_satisfied"]].tolist(), result

    assert passing(0.5, "lower")[0] == [far]
    assert passing(0.5, "lower")[1].best["smiles"] == far
    assert passing(1.0, "lower")[0] == [near, far]


def test_the_inputs_do_not_have_to_be_unlike_themselves(caplog, verbose_logger):
    # the input's score stays the one to beat, although it is 1.0 similar to itself
    annotators = [_primary({"CCO": 5, "c1ccncc1": 2}), _tanimoto(0.5, "lower")]

    with caplog.at_level("WARNING"):
        result = _search(Sampler({"CCO": [["c1ccncc1"]]}), annotators, n_rounds=1)

    assert result.rounds[0]["guardrails_satisfied"].tolist() == [True]
    assert result.rounds[1]["guardrails_satisfied"].tolist() == [True]
    assert result.best is None and not result.summary["is_new_best"][1]
    assert not any("does not satisfy" in r.message for r in caplog.records)


# --- compounds ---------------------------------------------------------------------


def test_a_compound_that_is_any_of_the_seeds_is_dropped(caplog, verbose_logger):
    # s1 is proposed for s0 as its other tautomer; in round 2, s2 (CCC) comes back
    hydroxy, oxo = "Oc1ccccn1", "O=c1cccc[nH]1"
    table = {"CCO": [[oxo, "CCC"], ["CCC", "CCN"]], "CCC": [["CCO", "CCF"]]}
    scores = {"CCO": 1, hydroxy: 1, oxo: 9, "CCC": 2, "CCN": 3, "CCF": 4}

    with caplog.at_level("INFO"):
        result = _search(Sampler(table), scores, ["CCO", hydroxy], n_rounds=2)

    assert result.rounds[1]["smiles"].tolist() == ["CCC"]
    assert result.rounds[2][["smiles", "seed"]].values.tolist() == [
        ["CCN", "s0"],
        ["CCF", "s2"],
    ]
    assert any("Round 1: 1 compound(s) dropped" in r.message for r in caplog.records)


def test_two_inputs_cannot_be_the_same_molecule():
    with pytest.raises(ValueError, match="seeds s0 and s2 are the same molecule"):
        _search(Sampler({}), {"CCO": 1}, ["Oc1ccccn1", "CCO", "O=c1cccc[nH]1"])


def test_a_compound_is_scored_once_and_marked_when_it_comes_back():
    table = {
        "CCO": [["CCC", "CCN"], ["CCN", "CCF"]],
        "CO": [["CCN"], ["CCS"]],
    }
    scorer = Scores({"CCO": 0, "CO": 0, "CCC": 1, "CCN": 2, "CCF": 3, "CCS": 1})
    annotators = [AnnotatorSpec("score", scorer, NO_CUTOFF, "higher")]

    result = _search(Sampler(table), annotators, ["CCO", "CO"], n_rounds=2, new_seeds=0)

    # in round 1 both seeds give CCN: a row of each, one calculation
    assert result.rounds[1][["smiles", "seed", "new"]].values.tolist() == [
        ["CCN", "s0", True],
        ["CCC", "s0", True],
        ["CCN", "s1", True],
    ]
    known = result.rounds[2].set_index("smiles").loc["CCN"]
    assert known["score"] == 2 and not known["new"]
    assert sorted(scorer.asked) == sorted(["CCO", "CO", "CCC", "CCN", "CCF", "CCS"])
    compounds = result.compounds.set_index("smiles")
    assert compounds.index.tolist() == ["CCF", "CCN", "CCC", "CCS"]
    assert compounds.loc["CCN", "pairs"] == "s0-gen|s1-gen"
    assert compounds.loc["CCN", "first_round"] == 1
    assert result.summary["compounds"].tolist() == [2, 2, 3]
    assert result.summary["new_compounds"].tolist() == [2, 2, 2]


def test_a_compound_that_cannot_be_scored_stays_and_never_wins():
    # a radical is a molecule like any other; "C1CC" cannot even be read
    table = {"CCO": [["C1CC", "[CH2]CO", "CCN", "CCS"]]}
    scores = {"CCO": 1, "[CH2]CO": 5, "CCN": 2}  # CCS cannot be scored

    result = _search(
        Sampler(table), [_primary(scores), _tanimoto(1.0, "lower")], n_rounds=1
    )

    assert result.best["smiles"] == "[CH2]CO"
    table = result.rounds[1].set_index("smiles")
    assert table.index.tolist() == ["[CH2]CO", "CCN", "C1CC", "CCS"]
    assert not table.loc["C1CC", "guardrails_satisfied"]
    for column in ("score", "tanimoto", "nearest_seed", "tanimoto_to_seed"):
        assert pd.isna(table.loc["C1CC", column])
    assert result.pairs["passing"].tolist() == [2]
    assert result.compounds["smiles"].tolist()[:2] == ["[CH2]CO", "CCN"]


def test_guard_rails_decide_who_wins_who_is_a_seed_and_a_pair_s_rating():
    table = {"CCO": [["CCC", "CCN", "CCF"]]}
    guard = _guard({"CCO": 1, "CCC": 1, "CCN": 0, "CCF": 1}, 0.5)
    annotators = [_primary({"CCO": 0, "CCC": 2, "CCN": 9, "CCF": 3}), guard]

    result = _search(Sampler(table), annotators, n_rounds=2, new_seeds=5)

    assert result.best["smiles"] == "CCF"
    assert result.seeds["smiles"].tolist() == ["CCO", "CCF", "CCC"]
    assert result.pairs["rating"].tolist()[0] == 2.5


@pytest.mark.parametrize("guarded", [True, False])
def test_tanimoto_is_the_highest_to_any_seed_so_far(guarded):
    # propanol comes from benzene (s0) but looks like ethanol (s1); butanol comes
    # from propanol (s2), and is closest to it
    table = {"c1ccccc1": [["CCCO"]], "CCCO": [["CCCCO"]]}
    scores = {"c1ccccc1": 1, "CCO": 1, "CCCO": 2, "CCCCO": 3}
    # the measure is always in the tables, with a guard-rail or without
    annotators = [_primary(scores), *[_tanimoto(1.0, "lower")] * guarded]

    result = _search(Sampler(table), annotators, ["c1ccccc1", "CCO"], n_rounds=2)

    [first] = result.rounds[1].to_dict("records")
    assert (first["seed"], first["nearest_seed"]) == ("s0", "s1")
    assert first["tanimoto"] > 0.4 and first["tanimoto_to_seed"] == 0.0
    [second] = result.rounds[2].query("seed == 's2'").to_dict("records")
    assert second["nearest_seed"] == "s2"
    assert second["tanimoto_to_seed"] == second["tanimoto"]
    compounds = result.compounds.set_index("smiles")
    for row in (first, second):
        for column in ("tanimoto", "tanimoto_to_seed", "nearest_seed"):
            assert compounds.loc[row["smiles"], column] == row[column]


def test_only_a_tanimoto_annotator_can_be_called_tanimoto():
    primary = AnnotatorSpec("tanimoto", Scores({"CCO": 1}), NO_CUTOFF, "higher")
    with pytest.raises(ValueError, match="only for a TanimotoAnnotator"):
        _search(Sampler({}), [primary])


def test_a_look_alike_with_another_inchikey_is_accepted():
    # Morgan bits ignore stereo: both hands of alanine score 1.0
    seed, other = "C[C@H](N)C(=O)O", "C[C@@H](N)C(=O)O"

    result = _search(
        Sampler({seed: [[seed, other]]}),
        [_primary({seed: 1, other: 2}), _tanimoto(1.0, "lower")],
        seed,
        n_rounds=1,
    )

    assert result.rounds[1]["smiles"].tolist() == [other]
    assert result.rounds[1]["tanimoto"].tolist() == [1.0]
    assert result.best["smiles"] == other


# --- when it stops --------------------------------------------------------------------


GROWING = {
    "CCO": [["CCC"]],
    "CCC": [["CCCC"]],
    "CCCC": [["CCCCC"]],
    "CCCCC": [["CCCCCC"]],
}


def _growing(*values):
    return dict(zip(["CCO", "CCC", "CCCC", "CCCCC", "CCCCCC"], values))


def test_it_stops_when_a_compound_meets_the_cutoff():
    scores = _growing(1, 2, 3, 4, 5)

    result = _search(Sampler(GROWING), [_primary(scores, 3.0)])

    assert result.best["smiles"] == "CCCC" and len(result.rounds) == 3
    assert result.stopped == "a compound meets the cutoff (3)"
    assert result.rounds[2]["cutoff_satisfied"].tolist()[0]


def test_an_input_that_meets_the_cutoff_does_not_stop_it():
    result = _search(Sampler(GROWING), [_primary(_growing(9, 1, 2, 3, 4), 8.0)])

    assert len(result.rounds) > 2 and result.best is None


def test_a_cutoff_counts_only_for_a_compound_that_passes_the_guard_rails():
    guard = _guard(_growing(1, 0, 1, 1, 1), 0.5)
    table = {"CCO": [["CCC"], ["CCCC"]]}

    result = _search(Sampler(table), [_primary(_growing(1, 5, 5, 5, 5), 3.0), guard])

    # CCC meets the cutoff but not the guard-rail: its pair has no rating either
    assert result.stopped == "there is nothing left to run"
    assert result.best is None


@pytest.mark.parametrize("cutoff", [NO_CUTOFF, float("inf"), float("-inf")])
def test_without_a_cutoff_it_runs_all_its_rounds(cutoff):
    annotators = [_primary(_growing(1, 2, 3, 4, 5), cutoff)]

    result = _search(Sampler(GROWING), annotators, n_rounds=3)

    assert result.stopped == "it reached its 3 round(s)"
    assert result.summary["round"].tolist() == [0, 1, 2, 3]
    assert result.summary["is_new_best"].all()


def test_rounds_in_a_row_without_improvement_stop_it():
    worse = _growing(9, 5, 4, 3, 2)

    result = _search(Sampler(GROWING), worse, max_stale_rounds=2)
    patient = _search(Sampler(GROWING), worse, max_stale_rounds=0, n_rounds=4)

    assert result.stopped == "2 round(s) in a row brought no improvement"
    assert len(result.rounds) == 3 and result.best is None
    assert patient.stopped == "it reached its 4 round(s)"


def test_an_improvement_starts_the_count_again():
    scores = _growing(3, 2, 4, 1, 1)

    result = _search(Sampler(GROWING), scores, max_stale_rounds=2)

    assert result.summary["is_new_best"].tolist() == [True, False, True, False, False]


def test_tolerance_is_the_least_gain_that_counts():
    small_gains = _growing(1.0, 1.05, 1.08, 1.2, 1.3)

    result = _search(Sampler(GROWING), small_gains, tolerance=0.1, n_rounds=3)

    # 1.08 is over 1.05 but not 0.1 over 1.0, the last one that counted
    assert result.summary["is_new_best"].tolist() == [True, False, False, True]


def test_lower_is_better_when_the_primary_says_so():
    annotators = [_primary(_growing(5, 4, 3, 6, 7), direction="lower")]

    result = _search(Sampler(GROWING), annotators, n_rounds=2)

    assert result.best["score"] == 3
    assert result.compounds["score"].tolist() == [3, 4]


def test_inputs_that_break_a_guard_rail_can_be_beaten_by_any_compound(
    caplog, verbose_logger
):
    annotators = [_primary({"CCO": 9, "CCC": 1}), _guard({"CCO": 0, "CCC": 1}, 0.5)]

    with caplog.at_level("WARNING"):
        result = _search(Sampler({"CCO": [["CCC"]]}), annotators, n_rounds=1)

    assert result.summary["is_new_best"].tolist() == [False, True]
    assert result.best["smiles"] == "CCC"
    assert any("does not satisfy the guard-rail" in r.message for r in caplog.records)


# --- what fails -----------------------------------------------------------------------


def test_a_failed_call_is_skipped_and_reported(caplog):
    good = Sampler({"CCO": [["CCC"], ["CCF"]]}, "good")
    bad = Sampler({"CCO": [ModelFailed("bad on s0: out of memory")]}, "bad")
    once = Sampler({"CCO": [["CCN"], ModelFailed("node lost"), ["CCS"]]}, "once")
    scores = {"CCO": 0, "CCC": 1, "CCN": 2, "CCF": 3, "CCS": 4}

    with caplog.at_level("WARNING"):
        result = _search([good, bad, once], scores, n_rounds=3, new_seeds=0)

    # one that never worked is not tried again; one that did, is
    assert bad.asked == ["CCO"] and once.asked == ["CCO"] * 3
    pairs = result.pairs[result.pairs["sampler"] != "good"]
    assert pairs[["sampler", "attempt", "state"]].values.tolist() == [
        ["bad", 1, "failed"],
        ["once", 1, "done"],
        ["once", 2, "failed"],
        ["once", 3, "done"],
    ]
    assert result.best["smiles"] == "CCS"
    assert any("out of memory" in r.message for r in caplog.records)


def test_it_stops_when_every_call_of_a_round_fails():
    table = {"CCO": [["CCC"]], "CCC": [ModelFailed("boom")]}

    with pytest.raises(
        RuntimeError, match="(?s)every sampler call of round 2.*boom"
    ) as e:
        _search(Sampler(table, repeatable=False), {"CCO": 0, "CCC": 1})

    assert e.value.partial.summary["round"].tolist() == [0, 1]


def test_a_failed_annotator_stops_it_and_keeps_the_rounds_before():
    class Failing(Scores):
        def score(self, smiles_list):
            if "CCCC" in smiles_list:
                raise ModelFailed("score on s1: boom")
            return super().score(smiles_list)

    annotators = [
        AnnotatorSpec("score", Failing(_growing(1, 2, 3, 4, 5)), NO_CUTOFF, "higher")
    ]

    with pytest.raises(RuntimeError, match="boom") as error:
        _search(Sampler(GROWING), annotators)

    partial = error.value.partial
    assert set(partial.rounds) == {0, 1} and partial.best["smiles"] == "CCC"
    assert partial.stopped == ""


def test_a_stop_before_the_inputs_are_scored_has_nothing_to_keep():
    class Interrupted:
        def score(self, smiles_list):
            raise KeyboardInterrupt

    annotators = [AnnotatorSpec("score", Interrupted(), NO_CUTOFF, "higher")]
    with pytest.raises(KeyboardInterrupt) as error:
        _search(Sampler({}), annotators)

    assert not hasattr(error.value, "partial")


def test_an_input_the_primary_cannot_score_is_left_out(caplog, verbose_logger):
    gen = Sampler({"CCO": [["CCC"]], "CO": [["CCN"]]})

    with caplog.at_level("WARNING"):
        result = _search(gen, {"CCO": 1, "CCC": 2, "CCN": 3}, ["CCO", "CO"], n_rounds=1)

    assert gen.asked == ["CCO"]
    assert result.seeds["seed"].tolist() == ["s0", "s1"]
    assert any("s1: score could not score CO" in r.message for r in caplog.records)
    with pytest.raises(ValueError, match="could not score any of the seeds"):
        _search(gen, {"CCC": 2}, "CO")


# --- what it refuses ------------------------------------------------------------------


def test_it_refuses_what_it_cannot_search_with():
    never = Sampler({"CCO": [AssertionError("called")]})
    one = _primary({"CCO": 1})
    two = [one, dataclasses.replace(one, annotator_id="b")]
    reserved = [dataclasses.replace(one, annotator_id="new")]
    for samplers, annotators, seeds, message in (
        ([], [one], "CCO", "at least one sampler"),
        (never, [one], [], "at least one seed"),
        (never, [], "CCO", "must not be empty"),
        (never, [_guard({}, 0.5)], "CCO", "a primary annotator is required"),
        (never, two, "CCO", r"one primary annotator only, got 2 \(score, b\)"),
        (never, reserved, "CCO", "reserved"),
        ([never, never], [one], "CCO", "unique model_id"),
    ):
        with pytest.raises(ValueError, match=message):
            search(samplers, annotators, seeds)


def test_a_higher_tanimoto_primary_warns(caplog, verbose_logger):
    annotators = [AnnotatorSpec("tanimoto", TanimotoAnnotator(), 0.5, "higher")]

    with caplog.at_level("WARNING"):
        _search(Sampler({"CCO": [["CO"]]}), annotators, n_rounds=1)

    assert any("is the primary" in r.message for r in caplog.records)


# --- its tables, and continuing a stopped run -------------------------------------------


def _varied_run(checkpoint=None, stop_at=None, n_rounds=4):
    """Two inputs, a guard-rail, repeats, a failure and an empty pair."""
    a = Sampler(
        {
            "CCO": [["CCC", "CCN"], ["CCF", "C1CC"], ["CCCF"]],
            "CO": [["CCN", "CCS"], ModelFailed("lost"), ["CCCS"]],
            "CCS": [["CCCCS", "CCC"], ["CCCCCS"]],
            "CCCCS": [["CCCCCCS"]],
        },
        "a",
    )
    b = Sampler({"CCO": [["CCCl", "CCC"]], "CCS": [["CCBr"]]}, "b", repeatable=False)
    names = [
        "CCO",
        "CO",
        "CCC",
        "CCN",
        "CCF",
        "CCS",
        "CCCF",
        "CCCS",
        "CCCCS",
        "CCCCCS",
        "CCCCCCS",
        "CCCl",
        "CCBr",
    ]
    # values that a careless round trip through a file would change
    scores = {s: k / 7 + 0.1 + 0.2 for k, s in enumerate(names)}
    guard = dict.fromkeys(names, 1.0) | {"CCBr": 0.0}
    annotators = [_primary(scores), _guard(guard, 0.5), _tanimoto(1.0, "lower")]
    if stop_at is not None:
        real, seen = a.sample, []

        def sample(smiles):
            seen.append(smiles)
            if len(seen) > stop_at:
                raise KeyboardInterrupt
            return real(smiles)

        a.sample = sample
    result = _search(
        [a, b],
        annotators,
        ["CCO", "CO"],
        checkpoint=checkpoint,
        n_rounds=n_rounds,
        new_seeds=1,
        max_pairs=2,
        top_compounds=2,
    )
    return result, a


def _tables(folder):
    return {
        path.name: path.read_text()
        for path in sorted(folder.glob("*.csv"))
        if path.name != "pairs.csv"
    } | {
        "pairs.csv": pd.read_csv(folder / "pairs.csv")
        .drop(columns="seconds")
        .to_csv(index=False)
    }


@pytest.mark.parametrize("stop_at", [2, 3, 4, 5, 6, 7])
def test_a_stopped_run_continued_ends_as_an_uninterrupted_one(tmp_path, stop_at):
    whole, _ = _varied_run(tmp_path / "whole")
    write_result(whole, tmp_path / "whole")
    states = set(whole.pairs["state"])
    assert states == {"done", "empty", "failed"} and len(whole.rounds) == 5

    with pytest.raises(KeyboardInterrupt) as error:
        _varied_run(tmp_path / "cut", stop_at=stop_at)
    write_result(error.value.partial, tmp_path / "cut")
    done = len(error.value.partial.rounds) - 1
    earlier = error.value.partial.pairs.query("sampler == 'a'")

    # the sampler goes on from the attempts of the finished rounds
    seeds = error.value.partial.seeds.set_index("seed")["smiles"]
    made = earlier["seed"].map(seeds).tolist()
    original = Sampler.__init__

    def remembering(self, table, model_id="gen", repeatable=True):
        original(self, table, model_id, repeatable)
        if model_id == "a":
            self.asked = list(made)

    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(Sampler, "__init__", remembering)
        continued, a = _varied_run(tmp_path / "cut")
    write_result(continued, tmp_path / "cut")

    assert len(a.asked) == len(whole.pairs.query("sampler == 'a'"))
    assert 1 <= done < 4 or stop_at == 2
    assert _tables(tmp_path / "cut") == _tables(tmp_path / "whole")


def test_a_finished_run_called_again_runs_no_model(tmp_path):
    first, _ = _varied_run(tmp_path)

    again, a = _varied_run(tmp_path)

    assert a.asked == []
    assert again.stopped == first.stopped and again.best == first.best


def test_a_half_written_round_is_run_again(tmp_path):
    _varied_run(tmp_path)
    (tmp_path / "round4.csv").rename(tmp_path / "round4.csv.partial")

    _, a = _varied_run(tmp_path)

    assert len(a.asked) > 0
    assert (tmp_path / "round4.csv").is_file()


def test_saved_rounds_of_another_run_are_refused(tmp_path):
    gen = Sampler(GROWING)
    _search(gen, _growing(1, 2, 3, 4, 5), checkpoint=tmp_path, n_rounds=2)

    guarded = [_primary(_growing(1, 2, 3, 4, 5)), _guard({}, 0.0)]
    with pytest.raises(ValueError, match="round0.csv was not made by this run"):
        _search(gen, guarded, checkpoint=tmp_path)
    with pytest.raises(ValueError, match="other seed-sampler pairs"):
        _search(gen, _growing(1, 2, 3, 4, 5), checkpoint=tmp_path, new_seeds=0)


def test_a_round_killed_while_being_written_leaves_no_table(tmp_path, monkeypatch):
    real = pd.DataFrame.to_csv

    def killed_writing_round_2(self, path, *args, **kwargs):
        if "round2" in str(path):
            with open(path, "w") as f:
                f.write("smiles,source\nCC")
            raise KeyboardInterrupt
        return real(self, path, *args, **kwargs)

    monkeypatch.setattr(pd.DataFrame, "to_csv", killed_writing_round_2)
    with pytest.raises(KeyboardInterrupt) as error:
        _varied_run(tmp_path)

    assert set(error.value.partial.rounds) == {0, 1}
    assert not (tmp_path / "round2.csv").exists()


def test_each_table_has_its_columns(tmp_path):
    result, _ = _varied_run(n_rounds=1)
    write_result(result, tmp_path / "deep" / "folder")

    folder = tmp_path / "deep" / "folder"
    columns = {p.stem: p.read_text().splitlines()[0] for p in folder.iterdir()}
    scored = "score,guard,tanimoto,nearest_seed,cutoff_satisfied,guardrails_satisfied"
    rounds = f"smiles,seed,source,new,{scored},tanimoto_to_seed"
    assert columns == {
        "round0": rounds,
        "round1": rounds,
        "summary": "round,seed,smiles,score,is_new_best,source,new_seeds,new_pairs,"
        "repeated_pairs,compounds,new_compounds",
        "pairs": "round,seed,sampler,attempt,state,compounds,new_to_pair,new_to_run,"
        "passing,rating,seconds",
        "seeds": "seed,smiles,inchikey,score,round,from_seed,from_sampler,input",
        "compounds": f"smiles,inchikey,{scored},tanimoto_to_seed,first_round,pairs",
    }


def test_each_step_of_a_round_reaches_the_executor_as_one_batch():
    class Recording(execution.LocalExecutor):
        label, batches = None, []

        def map(self, function, items):
            self.batches.append((self.label, len(items)))
            return super().map(function, items)

        def stage(self, label):
            self.label = label
            return super().stage(label)

    recorder = Recording()
    annotators = [
        _primary(dict.fromkeys(["CCO", "CO", "CCC", "CCN"], 1.0)),
        _guard({}, 0.5),
    ]
    a, b = Sampler({"CCO": [["CCC"]], "CO": [["CCN"]]}, "a"), Sampler({}, "b")

    with execution.use(recorder):
        _search([a, b], annotators, ["CCO", "CO"], n_rounds=1)

    assert recorder.batches == [
        ("Round 0 · annotation", 4),  # 2 seeds x 2 annotators
        ("Round 1 · sampling", 4),  # 2 seeds x 2 samplers
        ("Round 1 · annotation", 4),
    ]
    assert math.isnan(NO_CUTOFF)
