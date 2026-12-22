"""Samplers: the Hub models that propose molecules around a seed.

Generative models make new ones; similarity-search models look up the seed's
nearest neighbours in a library of known compounds. A run treats both alike; the
catalog says which kind each model is.
"""

import time

from .. import execution
from ..hub.client import HubModel
from ..utils.logging import logger
from ._smiles import candidates_from_output


class SeedRequiredError(ValueError):
    """Raised when a sampler that needs a seed molecule is called without one."""


class HubSampler:
    """
    A generative or similarity-search model from the Ersilia Model Hub.

    Works with any Hub model that takes one compound and returns molecules in
    `smi_*` columns. How much of the input survives is model-specific: among
    generators, scaffold-based models rebuild from the input's Murcko scaffold,
    fragment-growing ones keep only a small ring fragment, and whole-molecule
    ones edit the input directly. Across six common generators, mean Tanimoto to
    the input ranges from about 0.13 to 0.68 (benchmark in
    ersilia-os/ersilia#1919).

    Parameters
    ----------
    model_id : str
        Ersilia identifier of the model (e.g. "eos9taz").
    version : str
        Its major version (e.g. "v1"): the SIF image it runs from.
    """

    def __init__(self, model_id: str, version: str):
        self.model_id = model_id
        self._hub_model = HubModel(model_id, version)

    def sample(self, seed_smiles: str | None) -> list[str]:
        """
        Propose molecules around a seed.

        Parameters
        ----------
        seed_smiles : str
            SMILES of the seed molecule.

        Returns
        -------
        list[str]
            Unique, RDKit-canonical SMILES in the model's own order, without the
            seed itself and any output RDKit cannot parse.

        Raises
        ------
        SeedRequiredError
            If `seed_smiles` is `None`: these models take one compound as input.
        """
        if seed_smiles is None:
            raise SeedRequiredError(f"{self.model_id} requires a seed molecule")
        return candidates_from_output(self._hub_model.run([seed_smiles]), seed_smiles)

    @property
    def elapsed(self) -> float | None:
        """How long the model itself ran on the last call, in seconds."""
        return self._hub_model.elapsed


class SamplerPool:
    """
    Several samplers run side by side on the same seed.

    Parameters
    ----------
    samplers : list
        Objects with a `model_id` and a `sample(seed_smiles)` method, e.g.
        `HubSampler`.
    """

    def __init__(self, samplers: list):
        self.samplers = list(samplers)

    def sample_by_model(self, seed_smiles: str | None) -> dict[str, list[str]]:
        """
        Run every sampler, keeping track of which model proposed what.

        Parameters
        ----------
        seed_smiles : str
            SMILES of the seed molecule.

        Returns
        -------
        dict[str, list[str]]
            Each model's molecules, by model id. A sampler that needs a seed and
            got none is skipped with a warning and has no molecules.
        """
        results = execution.current().map(
            lambda sampler: self._sample_one(sampler, seed_smiles), self.samplers
        )
        return {s.model_id: result for s, result in zip(self.samplers, results)}

    @staticmethod
    def _sample_one(sampler, seed_smiles: str | None) -> list[str]:
        start = time.monotonic()
        try:
            result = sampler.sample(seed_smiles)
        except SeedRequiredError:
            logger.warning(f"{sampler.model_id}: requires a seed molecule, skipped")
            return []
        # the model's own run time when it reports one: on a cluster the call
        # also waits in the queue
        elapsed = getattr(sampler, "elapsed", None) or time.monotonic() - start
        log = logger.info if result else logger.warning
        log(
            f"{sampler.model_id}: contributed {len(result)} candidates for this seed "
            f"({elapsed:.1f}s)"
        )
        return result
