import re

import pandas as pd
import pytest

from chemsampler.models.sampler import HubSampler, SamplerPool, SeedRequiredError


class FakeHubModel:
    """Stands in for HubModel: ranked outputs with the seed, junk and a repeat."""

    def __init__(self, model_id, version=None):
        self.model_id = model_id
        self.elapsed = 1.25

    def run(self, smiles_list):
        outputs = ["CCO", "CCN", "not-a-smiles", "CCC", "CCN"]
        return pd.DataFrame({f"smi_{k}": [s] for k, s in enumerate(outputs)})


class StubSampler:
    """Stands in for a HubSampler."""

    def __init__(self, model_id, candidates):
        self.model_id = model_id
        self._candidates = candidates

    def sample(self, seed_smiles):
        return list(self._candidates)


@pytest.fixture(autouse=True)
def fake_hub_model(monkeypatch):
    monkeypatch.setattr("chemsampler.models.sampler.HubModel", FakeHubModel)


def test_a_sample_drops_the_seed_junk_and_repeats_and_keeps_the_order():
    assert HubSampler("eos8nyg", "v1").sample("CCO") == ["CCN", "CCC"]


def test_a_hub_sampler_needs_a_seed():
    with pytest.raises(SeedRequiredError, match="eos9taz requires a seed"):
        HubSampler("eos9taz", "v1").sample(None)


def test_a_pool_keeps_what_each_model_proposed_and_logs_its_time(caplog):
    pool = SamplerPool([HubSampler("eos9taz", "v1"), StubSampler("b", ["CCC"])])

    with caplog.at_level("INFO"):
        by_model = pool.sample_by_model("CCO")

    assert by_model == {"eos9taz": ["CCN", "CCC"], "b": ["CCC"]}
    line = r"eos9taz: contributed 2 candidates for this seed \(1\.2s\)"
    assert any(re.fullmatch(line, r.message) for r in caplog.records)


def test_a_pool_warns_when_a_model_proposes_nothing_or_needs_a_seed(caplog):
    pool = SamplerPool(
        [StubSampler("a", ["CCO"]), StubSampler("b", []), HubSampler("eos9taz", "v1")]
    )

    with caplog.at_level("WARNING"):
        by_model = pool.sample_by_model(None)

    assert by_model == {"a": ["CCO"], "b": [], "eos9taz": []}
    messages = [r.message for r in caplog.records]
    assert any("b: contributed 0 candidates" in m for m in messages)
    assert any("eos9taz: requires a seed molecule, skipped" in m for m in messages)
