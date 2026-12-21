import time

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
        """What `_rdkit_scores` needs besides the molecules (the seed, for one)."""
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
            f"{self.name}: scored {len(smiles_list)} molecules ({elapsed:.1f}s)"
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
    Similarity to the run's seed: Morgan-fingerprint Tanimoto, on a 0-1 scale.

    Built without a seed; `hill_climb` binds the run's seed with `against`.

    Parameters
    ----------
    seed_smiles : str, optional
        The molecule candidates are compared with.
    """

    name = "tanimoto"

    def __init__(self, seed_smiles: str | None = None) -> None:
        self.seed_smiles = seed_smiles

    def against(self, seed_smiles: str) -> "TanimotoAnnotator":
        """A copy that compares candidates with `seed_smiles`."""
        return TanimotoAnnotator(seed_smiles)

    def args(self) -> list[str]:
        if self.seed_smiles is None:
            raise ValueError(NEEDS_SEED)
        return [self.seed_smiles]


#: Why a Tanimoto annotator cannot be scored without a seed.
NEEDS_SEED = (
    "tanimoto compares candidates with the seed: give one "
    "(input/smiles.csv or --seed-smiles)"
)

#: In-house annotators computed with RDKit, by the `model` name used in the
#: annotator inputs (`source: rdkit`).
RDKIT_ANNOTATORS = {
    "mw": MolecularWeightAnnotator,
    "qed": QEDAnnotator,
    "tanimoto": TanimotoAnnotator,
}
