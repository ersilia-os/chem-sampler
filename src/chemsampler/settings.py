"""The numbers that shape a search: what `chemsampler run`'s options set.

Kept free of heavy imports, so `run --help` can show the defaults at once.
"""

import math
from dataclasses import dataclass


@dataclass(frozen=True)
class Settings:
    """
    How far a search goes, and what it runs in each round (see `search.search`).

    Parameters
    ----------
    n_rounds : int, optional
        Most rounds, by default 10.
    new_seeds : int, optional
        How many of the best compounds so far become seeds in each round after
        the first, over all inputs, by default 5.
    max_pairs : int, optional
        Most earlier seed-sampler pairs run again in a round, on top of the new
        ones, by default 50.
    top_compounds : int, optional
        How many of a pair's best compounds are averaged to rate it, by default 3.
    max_attempts : int, optional
        Most times a pair is run, by default 5. A pair with a similarity model
        is only run once.
    max_seed_tanimoto : float, optional
        Highest Tanimoto similarity between the new seeds of one round, by
        default 1.0: no limit.
    max_stale_rounds : int, optional
        How many rounds in a row may bring no improvement before the run stops,
        by default 3; 0 never stops it.
    tolerance : float, optional
        How much a round must beat the best score by to count as an improvement,
        by default 0.0.

    Raises
    ------
    ValueError
        If a value is out of its range.
    """

    n_rounds: int = 10
    new_seeds: int = 5
    max_pairs: int = 50
    top_compounds: int = 3
    max_attempts: int = 5
    max_seed_tanimoto: float = 1.0
    max_stale_rounds: int = 3
    tolerance: float = 0.0

    def __post_init__(self) -> None:
        for name, least in (
            ("n_rounds", 1),
            ("new_seeds", 0),
            ("max_pairs", 0),
            ("top_compounds", 1),
            ("max_attempts", 1),
            ("max_stale_rounds", 0),
            ("tolerance", 0),
        ):
            value = getattr(self, name)
            if not (math.isfinite(value) and value >= least):
                raise ValueError(
                    f"{name.replace('_', '-')} must be at least {least}, got {value}"
                )
        if not 0 <= self.max_seed_tanimoto <= 1:
            raise ValueError(
                f"max-seed-tanimoto must be between 0 and 1, got "
                f"{self.max_seed_tanimoto}"
            )
