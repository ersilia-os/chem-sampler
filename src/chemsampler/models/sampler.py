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


class SamplerPool:
    """
    The samplers of a run: each works on every seed's molecule, one call a pair.

    Parameters
    ----------
    samplers : list
        Objects with a `model_id` and a `sample(smiles)` method, e.g.
        `HubSampler`.
    """

    def __init__(self, samplers: list):
        self.samplers = list(samplers)

    def sample(self, molecules: dict[str, str]) -> dict[str, dict[str, list[str]]]:
        """
        Run every sampler on every molecule, side by side on a cluster.

        Parameters
        ----------
        molecules : dict[str, str]
            The SMILES to start from, by seed id: each seed's current molecule.

        Returns
        -------
        dict[str, dict[str, list[str]]]
            What each sampler proposed, by seed id and then model id.
        """
        pairs = [(seed, s) for seed in molecules for s in self.samplers]
        found = execution.current().map(
            lambda pair: self._sample_one(*pair, molecules[pair[0]]), pairs
        )
        by_seed = {seed: {} for seed in molecules}
        for (seed, sampler), result in zip(pairs, found):
            by_seed[seed][sampler.model_id] = result
        return by_seed

    @staticmethod
    def _sample_one(seed: str, sampler, smiles: str) -> list[str]:
        start = time.monotonic()
        with execution.for_seed(seed):
            result = sampler.sample(smiles)
            name = execution.call_name(sampler.model_id)
        # the model's own run time when it reports one: on a cluster the call
        # also waits in the queue
        elapsed = getattr(sampler, "elapsed", None) or time.monotonic() - start
        log = logger.info if result else logger.warning
        log(f"{name}: contributed {len(result)} candidates ({elapsed:.1f}s)")
        return result
