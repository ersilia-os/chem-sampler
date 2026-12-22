import re

import pandas as pd
import pytest

from chemsampler.models.sampler import HubSampler, SamplerPool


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


def test_a_sample_drops_the_seed_and_repeats_and_keeps_the_order():
    # what RDKit cannot read stays, as the model wrote it
    found = HubSampler("eos8nyg", "v1").sample("CCO")

    assert found == ["CCN", "not-a-smiles", "CCC"]


def test_every_sampler_works_on_every_seed_and_logs_its_time(caplog):
    pool = SamplerPool([HubSampler("eos9taz", "v1"), StubSampler("b", ["CCC"])])

    with caplog.at_level("INFO"):
        by_seed = pool.sample({"s0": "CCO", "s1": "CCN"})

    assert by_seed == {
        "s0": {"eos9taz": ["CCN", "not-a-smiles", "CCC"], "b": ["CCC"]},
        "s1": {"eos9taz": ["CCO", "not-a-smiles", "CCC"], "b": ["CCC"]},
    }
    line = r"eos9taz on s1: contributed 3 candidates \(1\.2s\)"
    assert any(re.fullmatch(line, r.message) for r in caplog.records)


def test_a_sampler_that_proposes_nothing_is_a_warning(caplog):
    with caplog.at_level("WARNING"):
        by_seed = SamplerPool([StubSampler("b", [])]).sample({"s0": "CCO"})

    assert by_seed == {"s0": {"b": []}}
    assert any("b on s0: contributed 0" in r.message for r in caplog.records)
