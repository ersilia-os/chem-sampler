import pytest

from chemsampler.pairs import Pair, to_repeat
from chemsampler.settings import Settings


def _pair(seed, *scores, **kwargs):
    """A pair run once, whose compounds scored `scores` and all passed."""
    pair = Pair(seed, "gen", **kwargs)
    found = {f"{seed}-{k}": score for k, score in enumerate(scores)}
    pair.take(found, found)
    return pair


def _repeated(pairs, direction="lower", **settings):
    return [p.seed for p in to_repeat(pairs, Settings(**settings), direction)]


def test_a_pair_is_rated_by_its_best_compounds_over_all_its_attempts():
    pair = _pair("s0", 5.0, 1.0, 4.0, 3.0)
    assert pair.rating(3, "lower") == pytest.approx((1 + 3 + 4) / 3)
    assert pair.rating(3, "higher") == pytest.approx((5 + 4 + 3) / 3)

    assert pair.take(["s0-1", "x", "y"], {"s0-1": 1.0, "x": 2.0}) == 2
    assert pair.rating(3, "lower") == pytest.approx((1 + 2 + 3) / 3)
    assert pair.rating(1, "lower") == 1.0
    assert _pair("s1", 1.0, 2.0).rating(3, "lower") == 1.5  # only two passed


def test_better_pairs_found_later_push_out_the_old_ones():
    old, new, newer = _pair("s0", 1.5), _pair("s2", 1.3), _pair("s3", 1.4)

    assert _repeated([old], max_pairs=2) == ["s0"]
    assert _repeated([old, new, newer], max_pairs=2) == ["s2", "s3"]
    assert _repeated([old, new, newer], "higher", max_pairs=2) == ["s0", "s3"]
    assert _repeated([old, new], max_pairs=0) == []


def test_a_pair_is_not_run_again_without_reason():
    similarity = _pair("s0", 1.0, repeatable=False)
    empty, failed = Pair("s1", "gen"), Pair("s2", "gen")
    empty.take([], {})
    failed.fail()
    nothing_passed = Pair("s3", "gen")
    nothing_passed.take(["x"], {})
    stuck = _pair("s4", 1.0)
    stuck.take(["s4-0"], {"s4-0": 1.0})  # the same compound again
    emptied = _pair("s5", 1.0)
    emptied.take([], {})  # it gave compounds before, and now none

    pairs = [similarity, empty, failed, nothing_passed, stuck, emptied]
    assert _repeated(pairs) == []


def test_a_pair_stops_at_its_most_attempts_failures_included():
    pair = _pair("s0", 1.0)
    pair.fail()  # a rated pair may still be tried again

    assert _repeated([pair], max_attempts=3) == ["s0"]
    pair.take(["new"], {"new": 2.0})
    assert _repeated([pair], max_attempts=3) == []


def test_between_equals_the_one_tried_less_often_goes_first():
    twice, once = _pair("s0", 1.0), _pair("s1", 1.0)
    twice.take(["more"], {})

    assert _repeated([twice, once]) == ["s1", "s0"]


@pytest.mark.parametrize(
    "wrong, message",
    [
        ({"n_rounds": 0}, "n-rounds must be at least 1, got 0"),
        ({"new_seeds": -1}, "new-seeds must be at least 0"),
        ({"max_pairs": -1}, "max-pairs must be at least 0"),
        ({"top_compounds": 0}, "top-compounds must be at least 1"),
        ({"max_attempts": 0}, "max-attempts must be at least 1"),
        ({"max_stale_rounds": -1}, "max-stale-rounds must be at least 0"),
        ({"max_seed_tanimoto": 1.5}, "max-seed-tanimoto must be between 0 and 1"),
        ({"tolerance": float("nan")}, "tolerance must be at least 0"),
    ],
)
def test_settings_out_of_range_are_refused(wrong, message):
    with pytest.raises(ValueError, match=message):
        Settings(**wrong)
