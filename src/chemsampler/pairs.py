"""Seed-sampler pairs: how good each one is, and which to run again."""

from collections.abc import Iterable
from dataclasses import dataclass, field

from .settings import Settings


@dataclass
class Pair:
    """
    One seed with one sampler, and what its attempts have given so far.

    Parameters
    ----------
    seed, sampler : str
        The seed's id (`s0`) and the sampler's model id.
    repeatable : bool, optional
        False for a sampler that always gives the same compounds (a similarity
        model): the pair is run once. By default True.
    """

    seed: str
    sampler: str
    repeatable: bool = True
    #: How many times it has been run, failures included.
    attempts: int = 0
    #: Every compound it has given (by InChIKey).
    seen: set[str] = field(default_factory=set)
    #: The primary value of each compound that satisfied every guard-rail.
    scores: list[float] = field(default_factory=list)
    #: Whether its last attempt gave compounds, but none it had not given before.
    #: A failed attempt says nothing, so it leaves this as it was.
    exhausted: bool = False

    def take(self, compounds: Iterable[str], scores: dict[str, float]) -> int:
        """
        Add an attempt's compounds; how many of them are new to this pair.

        Parameters
        ----------
        compounds : iterable of str
            The InChIKeys of what the attempt gave.
        scores : dict[str, float]
            The primary value of those that satisfied every guard-rail.
        """
        self.attempts += 1
        new = [key for key in dict.fromkeys(compounds) if key not in self.seen]
        self.seen.update(new)
        self.scores += [scores[key] for key in new if key in scores]
        self.exhausted = not new
        return len(new)

    def fail(self) -> None:
        """Count an attempt whose job failed."""
        self.attempts += 1

    def rating(self, top: int, direction: str) -> float | None:
        """
        The mean of its `top` best scores over all its attempts (of those there
        are, if fewer); None when no compound has satisfied the guard-rails.
        """
        best = sorted(self.scores, reverse=direction == "higher")[:top]
        return sum(best) / len(best) if best else None

    def may_repeat(self, max_attempts: int) -> bool:
        """Whether another attempt could be worth it: see `to_repeat`."""
        return (
            self.repeatable
            and self.attempts < max_attempts
            and not self.exhausted
            and bool(self.scores)
        )


def to_repeat(pairs: Iterable[Pair], settings: Settings, direction: str) -> list[Pair]:
    """
    The pairs to run again, best first: at most `settings.max_pairs`.

    All pairs so far compete, by rating, so a pair that was good in an early
    round gives way to the better ones found later. A pair is left out when it
    cannot repeat (a similarity model), has had its `max_attempts`, gave nothing
    new the last time, or has no rating: it gave nothing, or nothing that
    satisfied the guard-rails, or its only jobs failed.
    """
    rated = [
        (pair.rating(settings.top_compounds, direction), pair)
        for pair in pairs
        if pair.may_repeat(settings.max_attempts)
    ]
    sign = -1 if direction == "higher" else 1
    # equals: the one tried less often, then the older one
    rated.sort(key=lambda found: (sign * found[0], found[1].attempts))
    return [pair for _, pair in rated[: settings.max_pairs]]
