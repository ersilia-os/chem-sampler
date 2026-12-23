import re

import pandas as pd
import pytest

from chemsampler.hub.client import ModelFailed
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


def test_each_call_is_one_seed_and_one_sampler_and_logs_its_time(caplog):
    pool = SamplerPool([HubSampler("eos9taz", "v1"), StubSampler("b", ["CCC"])])
    calls = [("s0", "CCO", "eos9taz"), ("s1", "CCN", "eos9taz"), ("s1", "CCN", "b")]

    with caplog.at_level("INFO"):
        first, second, third = pool.sample(calls)

    assert first.smiles == ["CCN", "not-a-smiles", "CCC"] and first.seconds == 1.25
    assert (second.seed, second.sampler) == ("s1", "eos9taz")
    assert second.smiles == ["CCO", "not-a-smiles", "CCC"]
    assert third.smiles == ["CCC"] and third.error is None
    line = r"eos9taz on s1: contributed 3 candidates \(1\.2s\)"
    assert any(re.fullmatch(line, r.message) for r in caplog.records)


def test_a_sampler_that_proposes_nothing_is_a_warning(caplog):
    with caplog.at_level("WARNING"):
        [found] = SamplerPool([StubSampler("b", [])]).sample([("s0", "CCO", "b")])

    assert found.smiles == [] and found.error is None
    assert any("b on s0: contributed 0" in r.message for r in caplog.records)


def test_a_model_that_fails_does_not_stop_the_others():
    class Crashing(StubSampler):
        def sample(self, seed_smiles):
            raise ModelFailed("a: out of memory")

    pool = SamplerPool([Crashing("a", []), StubSampler("b", ["CCC"])])

    failed, fine = pool.sample([("s0", "CCO", "a"), ("s0", "CCO", "b")])

    assert failed.error == "a: out of memory" and failed.smiles == []
    assert fine.smiles == ["CCC"]


def test_only_a_similarity_model_is_not_repeatable():
    assert HubSampler("eos9taz", "v1").repeatable
    assert not HubSampler("eos8nyg", "v1").repeatable
