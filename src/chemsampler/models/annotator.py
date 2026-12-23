import time

from .. import execution
from ..utils.logging import logger
from . import _rdkit_scores


class _RDKitAnnotator:
    """
    An in-house annotator: one RDKit score per molecule, from `_rdkit_scores`.

    Computed in chemsampler's own process, with the RDKit it pins, on the machine
    that drives the run (also for a cluster run): a few thousand molecules take
    seconds, far less than a cluster job would wait in the queue.
    """

    #: Its name in the annotator inputs (`source: rdkit`, `model: <name>`).
    name: str

    def args(self) -> list[str]:
        """What `_rdkit_scores` needs besides the molecules (the seeds, for one)."""
        return []

    def score(self, smiles_list: list[str]) -> dict[str, float]:
        """
        Score a list of SMILES.

        Parameters
        ----------
        smiles_list : list[str]
            SMILES strings to score.

        Returns
        -------
        dict[str, float]
            Mapping from input SMILES to its score; SMILES RDKit cannot parse are
            left out.
        """
        start = time.monotonic()
        values = _rdkit_scores.score(self.name, smiles_list, *self.args())
        scores = {
            smi: float(value)
            for smi, value in zip(smiles_list, values)
            if value is not None
        }
        elapsed = time.monotonic() - start
        logger.info(
            f"{execution.call_name(self.name)}: scored {len(smiles_list)} molecules "
            f"({elapsed:.1f}s)"
        )
        return scores


class MolecularWeightAnnotator(_RDKitAnnotator):
    """
    Molecular weight scorer using RDKit: no Ersilia model needed.

    Scores are in Daltons (g/mol). Use with direction="higher" (cutoff sets minimum)
    or direction="lower" (cutoff sets maximum).

    Example: For drug-like MW range of 250-450 Da, use two annotators or set
    direction="higher" with cutoff=250 to enforce minimum.
    """

    name = "mw"


class QEDAnnotator(_RDKitAnnotator):
    """
    Drug-likeness scorer using RDKit's own QED implementation (Bickerton et al.,
    2012): no Ersilia model needed.

    Scores are on a 0-1 scale, higher is better.
    """

    name = "qed"


class TanimotoAnnotator(_RDKitAnnotator):
    """
    Similarity to the seeds: each molecule's highest Morgan-fingerprint Tanimoto
    to any of them, on a 0-1 scale.

    Built without seeds; `search` binds all the seeds so far, the inputs and the
    later ones, in each round with `against`.

    Parameters
    ----------
    seeds : dict[str, str], optional
        The SMILES molecules are compared with, by seed id (`s0`).
    """

    name = "tanimoto"

    def __init__(self, seeds: dict[str, str] | None = None) -> None:
        self.seeds = dict(seeds or {})

    def against(self, seeds: dict[str, str]) -> "TanimotoAnnotator":
        """A copy that compares molecules with `seeds`."""
        return TanimotoAnnotator(seeds)

    def args(self) -> list[str]:
        if not self.seeds:
            raise ValueError(NEEDS_SEED)
        return list(self.seeds.values())

    def nearest(self, smiles_list: list[str]) -> dict[str, str]:
        """
        The id of the seed each molecule is most similar to, the one its score is
        about (the first of equals); SMILES RDKit cannot parse are left out.
        """
        ids = list(self.seeds)
        found = _rdkit_scores.nearest(self.args(), smiles_list)
        return {s: ids[n[1]] for s, n in zip(smiles_list, found) if n is not None}


#: Why a Tanimoto annotator cannot be scored without a seed.
NEEDS_SEED = (
    "tanimoto compares molecules with the seeds: give at least one "
    "(input/seeds.csv or --seed-smiles)"
)

#: In-house annotators computed with RDKit, by the `model` name used in the
#: annotator inputs (`source: rdkit`).
RDKIT_ANNOTATORS = {
    "mw": MolecularWeightAnnotator,
    "qed": QEDAnnotator,
    "tanimoto": TanimotoAnnotator,
}
