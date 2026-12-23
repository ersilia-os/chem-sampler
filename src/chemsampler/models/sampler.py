"""Samplers: the Hub models that propose molecules around a seed.

Generative models make new ones; similarity-search models look up the seed's
nearest neighbours in a library of known compounds. A run treats both alike; the
catalog says which kind each model is.
"""

import time
from dataclasses import dataclass

from .. import execution
from ..hub.client import SIMILARITY_MODEL_IDS, HubModel, ModelFailed
from ..utils.logging import logger
from ._smiles import candidates_from_output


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
        #: False for a similarity model: it always finds the same neighbours, so
        #: running it again on a seed is pointless.
        self.repeatable = model_id not in SIMILARITY_MODEL_IDS
        self._hub_model = HubModel(model_id, version)

    def sample(self, smiles: str) -> list[str]:
        """
        Propose molecules around one.

        Parameters
        ----------
        smiles : str
            SMILES of the molecule to start from.

        Returns
        -------
        list[str]
            Unique SMILES in the model's own order, without the molecule itself:
            canonical, or as the model wrote them where RDKit cannot read them.
        """
        return candidates_from_output(self._hub_model.run([smiles]), smiles)

    @property
    def elapsed(self) -> float | None:
        """How long the model itself ran on the last call, in seconds."""
        return self._hub_model.elapsed


@dataclass(frozen=True)
class Sampled:
    """What one call of a sampler on one seed gave."""

    seed: str
    sampler: str
    #: What it proposed, without the seed: empty if nothing, or if it failed.
    smiles: list[str]
    #: How long the model ran, in seconds.
    seconds: float | None
    #: Why the call failed, if it did.
    error: str | None = None


class SamplerPool:
    """
    The samplers of a run, called on many seeds at once.

    Parameters
    ----------
    samplers : list
        Objects with a `model_id` and a `sample(smiles)` method, e.g.
        `HubSampler`.
    """

    def __init__(self, samplers: list):
        self.samplers = {sampler.model_id: sampler for sampler in samplers}
        if len(self.samplers) != len(samplers):
            raise ValueError("samplers must have unique model_id values")

    def sample(self, calls: list[tuple[str, str, str]]) -> list[Sampled]:
        """
        Run each call: side by side on a cluster, one after another here.

        A model that fails does not stop the others: its `Sampled` says why.

        Parameters
        ----------
        calls : list[tuple[str, str, str]]
            The seed's id, its SMILES, and the sampler's model id.

        Returns
        -------
        list[Sampled]
            One per call, in order.
        """
        return execution.current().map(lambda call: self._sample_one(*call), calls)

    def _sample_one(self, seed: str, smiles: str, model_id: str) -> Sampled:
        sampler = self.samplers[model_id]
        start = time.monotonic()
        with execution.for_seed(seed):
            name = execution.call_name(model_id)
            try:
                found = sampler.sample(smiles)
            except ModelFailed as e:
                return Sampled(seed, model_id, [], None, str(e))
        # the model's own run time when it reports one: on a cluster the call
        # also waits in the queue
        elapsed = getattr(sampler, "elapsed", None) or time.monotonic() - start
        log = logger.info if found else logger.warning
        log(f"{name}: contributed {len(found)} candidates ({elapsed:.1f}s)")
        return Sampled(seed, model_id, found, elapsed)
