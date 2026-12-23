import pandas as pd

from .. import execution
from ..hub.client import SIMILARITY_MODEL_IDS, HubModel
from ..utils.logging import logger
from ._smiles import read_smiles

#: A single oversized `run()` call degrades the served model and fails silently
#: past this scale (observed: 100k in one call collapsed to ~21% non-null after
#: ~25k molecules; six successive 10k calls against the same served model held
#: 99.3-99.5% non-null with zero errors). Chunk at this size regardless of input.
_MAX_CHUNK = 10_000


class HubAnnotator:
    """
    Scorer backed by an annotation model from the Ersilia Model Hub.

    Satisfies the same interface as `QEDAnnotator`, so it can be passed wherever an
    annotator is expected. Candidates are sent to the model in chunks of at most
    `_MAX_CHUNK`, each via its own `run()` call: these models are start-up dominated
    at the scale of a single round (hundreds to low thousands of molecules), so more
    calls cost little there, but a single call over tens of thousands of molecules
    has been observed to degrade the served model and fail silently.

    Parameters
    ----------
    model_id : str
        Ersilia identifier of the annotation model (e.g. "eos4zfy").
    version : str
        Its major version (e.g. "v1"): the SIF image it runs from.
    column : str, optional
        Output column to score on. Defaults to the model's single numeric output
        column; required when the model returns more than one.

    Raises
    ------
    ValueError
        If `model_id` is a similarity-search model.
    """

    def __init__(
        self,
        model_id: str,
        version: str,
        column: str | None = None,
    ):
        if model_id in SIMILARITY_MODEL_IDS:
            raise ValueError(
                f"{model_id} is a similarity-search model, not an annotator; "
                "use HubSampler"
            )
        self.model_id = model_id
        self.column = column
        self.version = version
        self._hub_model = HubModel(model_id, version)

    def score(self, smiles_list: list[str]) -> dict[str, float]:
        """
        Score a list of SMILES with the Hub model.

        Parameters
        ----------
        smiles_list : list[str]
            SMILES strings to score.

        Returns
        -------
        dict[str, float]
            Mapping from input SMILES to its score. Molecules the model could not
            process are omitted, so the result may be shorter than the input. So
            are SMILES RDKit cannot read, which are not sent: one of them can make
            a model fail on all the others.
        """
        readable = [s for s in smiles_list if read_smiles(s) is not None]
        elapsed = 0.0
        scores = {}
        for chunk_start in range(0, len(readable), _MAX_CHUNK):
            chunk = readable[chunk_start : chunk_start + _MAX_CHUNK]
            df = self._hub_model.run(chunk)
            elapsed += self._hub_model.elapsed
            column = self.column or self._infer_column(df)
            for smi, value in zip(chunk, df[column]):
                if pd.notna(value):
                    scores[smi] = float(value)

        name = execution.call_name(self.model_id)
        missing = len(smiles_list) - len(scores)
        if missing:
            logger.warning(
                f"{name}: {missing} of {len(smiles_list)} molecules could not be scored"
            )
        logger.info(f"{name}: scored {len(smiles_list)} molecules ({elapsed:.1f}s)")
        return scores

    def _infer_column(self, df: pd.DataFrame) -> str:
        """Pick the model's single numeric output column, ignoring input/key columns."""
        candidates = [
            c
            for c in df.columns
            if c not in ("key", "input", "smiles")
            and pd.api.types.is_numeric_dtype(df[c])
        ]
        if len(candidates) != 1:
            raise ValueError(
                f"{self.model_id} returns {len(candidates)} numeric columns {candidates}; "
                "pass column= to choose one."
            )
        return candidates[0]
