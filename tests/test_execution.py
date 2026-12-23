import pandas as pd

from chemsampler import execution
from chemsampler.hub.client import HubModel
from chemsampler.models.annotator import (
    QEDAnnotator,
)


class RecordingExecutor(execution.LocalExecutor):
    """Runs everything here, as the default does, and records how it was asked."""

    def __init__(self):
        self.label = None
        self.batches = []  # (stage label, number of calls made side by side)
        self.calls = []

    def map(self, function, items):
        items = list(items)
        self.batches.append((self.label, len(items)))
        return super().map(function, items)

    def run_model(self, model, smiles_list):
        self.calls.append(("model", model.model_id, list(smiles_list)))
        return execution.Ran(pd.DataFrame({"smi_0": ["CCN"]}), elapsed=1.5)

    def stage(self, label):
        self.label = label
        return super().stage(label)


def test_hub_models_go_through_the_current_executor_rdkit_scores_do_not():
    recorder = RecordingExecutor()
    model = HubModel("eos9taz", "v1")

    with execution.use(recorder):
        table = model.run(["CCO"])
        scores = QEDAnnotator().score(["CCO", "not_a_smiles"])

    assert table["smi_0"].tolist() == ["CCN"] and model.elapsed == 1.5
    assert recorder.calls == [("model", "eos9taz", ["CCO"])]
    assert list(scores) == ["CCO"]
    assert execution.current() is not recorder  # back to the default afterwards
