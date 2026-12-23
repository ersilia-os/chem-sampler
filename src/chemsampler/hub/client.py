import os
import shutil
import subprocess
import tempfile
import threading

import pandas as pd

from .. import execution
from ..utils.logging import logger
from . import sif

#: Hub models that look up a seed's nearest neighbours in a reference library
#: instead of generating molecules. Only these can be samplers: the Ersilia
#: Reference Library, COCONUT natural products, the Enamine Hit Locator, Enamine
#: Liquid Stock, Molport and the Enamine REAL sample. The Hub's other similarity
#: models call outside services.
SIMILARITY_MODEL_IDS = frozenset(
    {"eos8nyg", "eos1bgt", "eos80al", "eos3pu0", "eos9b1c", "eos8698"}
)


class ModelFailed(RuntimeError):
    """
    One model call that failed: the model crashed, ran out of time or memory, or
    left no output. Other calls may still be fine, unlike with the other errors
    (no image, no cluster).
    """


def read_output(path, what: str) -> pd.DataFrame:
    """A model's output table, or `ModelFailed` if it is not one."""
    try:
        return pd.read_csv(path)
    except (OSError, ValueError) as e:  # pandas' parsing errors are ValueErrors
        raise ModelFailed(f"{what}: its output cannot be read: {e}") from e


def not_allowed_similarity_message(model_id: str) -> str:
    """Error text for a similarity model chemsampler does not support."""
    allowed = ", ".join(sorted(SIMILARITY_MODEL_IDS))
    return (
        f"{model_id} is not meant to be used in chemsampler as a similarity "
        f"model. Choose from: {allowed}."
    )


class HubModel:
    """
    Thin wrapper for running an Ersilia Model Hub model on a list of SMILES.

    The model runs from its SIF image (`chemsampler.hub.sif`): its own
    `run.sh`, inside the image, as a one-shot process. No server, no port, no
    Ersilia session.

    Parameters
    ----------
    model_id : str
        Ersilia identifier of the model (e.g. "eos9taz").
    version : str
        Its major version (e.g. "v1"): the image it runs from.
    """

    def __init__(self, model_id: str, version: str):
        self.model_id = model_id
        self.version = version
        self._last = threading.local()  # one model runs on several seeds at once

    @property
    def elapsed(self) -> float | None:
        """How long the model itself ran on this thread's last call, in seconds."""
        return getattr(self._last, "elapsed", None)

    def run(self, smiles_list: list[str]) -> pd.DataFrame:
        """
        Run the model on a list of SMILES and return its raw output table.

        The call goes through the current executor (`chemsampler.execution`):
        here by default, or as a cluster job.

        Parameters
        ----------
        smiles_list : list[str]
            SMILES strings to run the model on.

        Returns
        -------
        pandas.DataFrame
            The model's output table, as written to its output CSV.
        """
        ran = execution.current().run_model(self, smiles_list)
        self._last.elapsed = ran.elapsed
        return ran.table

    def image(self, folder) -> tuple[str, dict]:
        """
        The path of the model's image in `folder`, and its record.

        Raises
        ------
        ValueError
            If the image or its record is not there.
        """
        hint = f"chemsampler fetch --local {self.model_id}@{self.version}"
        record = sif.find_images({self.model_id: self.version}, folder, hint)
        name = sif.image_name(self.model_id, self.version)
        return os.path.join(os.path.abspath(folder), name), record[self.model_id]

    def run_here(self, smiles_list: list[str], folder) -> pd.DataFrame:
        """Run the model on this machine from its image in `folder` (what
        `LocalExecutor` does)."""
        if shutil.which("singularity") is None:
            raise RuntimeError(
                "singularity is not installed here (Apptainer provides it): models "
                "run from SIF images"
            )
        image, record = self.image(folder)
        with tempfile.TemporaryDirectory(prefix="chemsampler-") as tmp_dir:
            pd.DataFrame({"smiles": smiles_list}).to_csv(
                os.path.join(tmp_dir, "input.csv"), index=False
            )
            argv = sif.run_argv(image, record["framework"], tmp_dir, "output.csv")
            try:
                result = subprocess.run(
                    argv, check=True, capture_output=True, text=True
                )
            except subprocess.CalledProcessError as e:
                raise ModelFailed(
                    f"{self.model_id}: run.sh failed (exit {e.returncode})\n"
                    f"stdout: {e.stdout}\nstderr: {e.stderr}"
                ) from e
            logger.debug(result.stdout)
            return read_output(os.path.join(tmp_dir, "output.csv"), self.model_id)
