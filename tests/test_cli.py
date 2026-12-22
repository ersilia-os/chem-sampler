import csv
import dataclasses
import importlib.metadata
import json
import re
from pathlib import Path

import pandas as pd
import pytest
from click.testing import CliRunner

from chemsampler import config, runs, store
from chemsampler.cli import cli
from chemsampler.hub import catalog
from chemsampler.settings import Settings

from .conftest import make_image, make_project


class FakeHubModel:
    """Stands in for HubModel so fake Hub models need no real Ersilia calls."""

    def __init__(self, model_id, version=None):
        self.model_id = model_id
        self.elapsed = 0.0

    def run(self, smiles_list):
        return pd.DataFrame({"smi_0": ["CCN"]})


@pytest.fixture(autouse=True)
def no_real_hub_calls(monkeypatch):
    for module in ("sampler", "hub_annotator"):
        monkeypatch.setattr(f"chemsampler.models.{module}.HubModel", FakeHubModel)
    monkeypatch.setattr(config, "validate_models", lambda **kwargs: None)


def _write_csv(path, header, rows):
    with open(path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(header)
        writer.writerows(rows)


ANNOTATOR_HEADER = ["source", "model", "version", "cutoff", "direction", "priority"]
QED = ["rdkit", "qed", "", "0.0", "higher", "primary"]


def _fetch(sif_dir, *model_ids):
    """Make models look fetched for a local run: an image (v1) and its record each."""
    for model in model_ids:
        make_image(sif_dir, model)


def _inputs(tmp_path, annotators=(QED,), fetched=True, version="v1"):
    """
    A project with these inputs (its two Hub models at `version`) and, unless
    `fetched` is False, their images in the test store.
    """
    root = tmp_path / "proj"
    make_project(root)
    folder = root / "input"
    _samplers(root, "eos9taz", "eos8nyg", version=version)
    _write_csv(folder / "annotators.csv", ANNOTATOR_HEADER, list(annotators))
    if fetched:
        _fetch(store.home() / "sif", "eos8nyg", "eos9taz")
    return root


def _samplers(root, *model_ids, version="v1"):
    """Make these the project's samplers."""
    rows = [[m, version] for m in model_ids]
    _write_csv(root / "input" / "samplers.csv", ["model", "version"], rows)


def _run_dir(root):
    """The one dated folder a run wrote under the project's runs/."""
    [folder] = list((root / "runs").iterdir())
    return folder


def _run(root, *args):
    return CliRunner().invoke(
        cli,
        [
            "run",
            "--local",
            "-p",
            str(root),
            "--seed-smiles",
            "CCO",
            "--n-rounds",
            "1",
            *args,
        ],
    )


# --- run ----------------------------------------------------------------------------


def test_run_writes_results_and_merges_the_samplers_candidates(tmp_path):
    root = _inputs(tmp_path)

    result = _run(root)

    assert result.exit_code == 0, result.output
    assert "ended because a compound meets the cutoff (0)" in result.output
    assert (_run_dir(root) / "summary.csv").exists()
    round1 = pd.read_csv(_run_dir(root) / "round1.csv")
    assert round1["source"].tolist() == ["eos9taz|eos8nyg"]


def test_a_guard_rail_annotator_acts_as_one_through_the_cli(tmp_path):
    root = _inputs(tmp_path, [QED, ["rdkit", "mw", "", "0-10", "range", "guard-rail"]])

    result = _run(root)

    assert result.exit_code == 0, result.output
    round1 = pd.read_csv(_run_dir(root) / "round1.csv")
    assert round1["guardrails_satisfied"].tolist() == [False]  # CCN weighs about 45 Da


@pytest.mark.parametrize("option", ["--mode", "--n-steps"])
def test_run_takes_no_mode(tmp_path, option):
    root = _inputs(tmp_path)

    result = _run(root, option, "2")

    assert result.exit_code == 2
    assert f"No such option: {option}" in result.output
    assert not list((root / "runs").iterdir())


def test_several_primaries_are_refused_before_anything_runs(tmp_path):
    root = _inputs(tmp_path, [QED, ["rdkit", "mw", "", "0", "higher", "primary"]])

    result = _run(root)

    assert result.exit_code == 1
    assert "one primary annotator only, got 2 (qed, mw)" in result.output
    assert not list((root / "runs").iterdir())


def test_a_primary_without_a_cutoff_runs_until_no_improvement(tmp_path):
    root = _inputs(tmp_path, [["rdkit", "qed", "", "nan", "higher", "primary"]])

    result = _run(root, "--n-rounds", "3")

    assert result.exit_code == 0, result.output
    saved = json.loads((_run_dir(root) / "inputs.json").read_text())
    assert saved["annotators"][0]["cutoff"] is None
    assert "cutoff" not in result.output
    assert pd.read_csv(_run_dir(root) / "round1.csv")["cutoff_satisfied"].isna().all()
    scored = _annotate("-p", str(root), "--smiles", "CCO")
    assert "qed [primary] (optimized, higher)" in scored.output
    assert "primary: no cutoff (optimized)" in scored.output


def test_run_needs_the_inputs_and_reports_errors_in_red(tmp_path):
    root = _inputs(tmp_path)
    (root / "input" / "samplers.csv").unlink()

    result = _run(root)

    assert result.exit_code == 1
    assert "samplers is required: write" in result.output
    assert not list((root / "runs").iterdir())


def test_a_run_with_nothing_fetched_says_to_run_fetch(tmp_path):
    root = _inputs(tmp_path, fetched=False)

    result = CliRunner().invoke(
        cli, ["run", "--local", "-p", str(root), "--seed-smiles", "CCO"]
    )

    assert result.exit_code == 1
    assert "no image in" in result.output and "eos9taz v1" in result.output
    assert "run `chemsampler fetch --local`" in result.output


def test_a_run_needs_a_seed(tmp_path):
    root = _inputs(
        tmp_path, [QED, ["rdkit", "tanimoto", "", "0.4", "higher", "guard-rail"]]
    )

    result = CliRunner().invoke(cli, ["run", "--local", "-p", str(root)])

    assert result.exit_code == 1
    assert "give a seed: input/seeds.csv" in result.output
    assert "--seed-smiles" in result.output
    assert not list((root / "runs").iterdir())


@pytest.mark.parametrize("smiles", ["CCO,CCN", "CCO CCN", "not-a-molecule"])
def test_seed_smiles_takes_one_smiles(tmp_path, smiles):
    root = _inputs(tmp_path)

    result = CliRunner().invoke(
        cli, ["run", "--local", "-p", str(root), "--seed-smiles", smiles]
    )

    assert result.exit_code == 1
    assert "--seed-smiles takes one SMILES" in result.output
    assert "put several seeds in input/seeds.csv" in result.output
    assert not list((root / "runs").iterdir())


def test_a_run_records_how_it_was_launched(tmp_path):
    root = _inputs(tmp_path)

    result = _run(root, "--tolerance", "0.1")

    assert result.exit_code == 0, result.output
    saved = json.loads((_run_dir(root) / "inputs.json").read_text())
    # the models are still there, with their versions
    assert saved["samplers"] == [
        {"model": "eos9taz", "version": "v1"},
        {"model": "eos8nyg", "version": "v1"},
    ]
    assert saved["run"] == {
        "id": _run_dir(root).name.rsplit("_", 1)[-1],
        "project": root.name,
        "chemsampler_version": importlib.metadata.version("chemsampler"),
        "seeds": {"s0": "CCO"},
        **dataclasses.asdict(Settings(n_rounds=1, tolerance=0.1)),
        "hpc": None,
        "max_wait": 60,
        "verbose": False,
        "status": "finished",
    }


def test_a_run_interrupted_before_any_round_keeps_its_record(tmp_path, monkeypatch):
    def interrupted(self, smiles_list):
        raise KeyboardInterrupt

    monkeypatch.setattr("chemsampler.models.annotator.QEDAnnotator.score", interrupted)
    root = _inputs(tmp_path)

    result = _run(root)

    assert result.exit_code == 0, result.output
    assert "Continue it with" in result.output
    assert "results written" not in result.output
    assert _record(root)["run"]["status"] == "stopped"


#: CCN (45.1 Da), the fake models' only candidate, beats the seed CCO (46.1 Da),
#: and the cutoff is out of reach, so the run goes on to round 2.
MW_LOWER = ["rdkit", "mw", "", "10", "lower", "primary"]


def _stop_in_round_2(monkeypatch, error):
    """Make the fake models raise `error` once round 1 has run both of them."""
    calls = []

    def run(self, smiles_list):
        calls.append(self.model_id)
        if len(calls) > 2:
            raise error
        return pd.DataFrame({"smi_0": ["CCN"]})

    monkeypatch.setattr(FakeHubModel, "run", run)


def test_ctrl_c_keeps_the_rounds_finished_before_it(tmp_path, monkeypatch):
    _stop_in_round_2(monkeypatch, KeyboardInterrupt())
    root = _inputs(tmp_path, [MW_LOWER])

    result = _run(root, "--n-rounds", "3")

    assert result.exit_code == 0, result.output
    assert "Partial results written" in result.output
    summary = pd.read_csv(_run_dir(root) / "summary.csv")
    assert summary["round"].tolist() == [0, 1]
    assert (_run_dir(root) / "round1.csv").exists()


def test_a_failing_model_keeps_the_rounds_finished_before_it(tmp_path, monkeypatch):
    _stop_in_round_2(monkeypatch, RuntimeError("eos9taz: run.sh failed (exit 1)"))
    root = _inputs(tmp_path, [MW_LOWER])

    result = _run(root, "--n-rounds", "3")

    assert result.exit_code == 1
    assert "eos9taz: run.sh failed (exit 1)" in result.output
    assert f"Finished rounds written to {_run_dir(root)}" in result.output
    summary = pd.read_csv(_run_dir(root) / "summary.csv")
    assert summary["round"].tolist() == [0, 1]


# --- resume -------------------------------------------------------------------------

#: Heavier molecules each round, so every round improves on the last.
MW_HIGHER = ["rdkit", "mw", "", "1000", "higher", "primary"]
HEAVIER = ["CCCC", "CCCCC", "CCCCCC"]


def _script(monkeypatch, *steps):
    """The generator's answers, one per call: a SMILES, an error, or a function."""
    steps = list(steps)

    def run(self, smiles_list):
        step = steps.pop(0)
        if isinstance(step, BaseException):
            raise step
        if callable(step):
            step()
        return pd.DataFrame({"smi_0": [step]})

    monkeypatch.setattr(FakeHubModel, "run", run)
    return steps


def test_the_report_gives_the_best_compound_and_why_the_run_ended(
    tmp_path, monkeypatch
):
    # lower is better: round 1 improves on the seed (CCO), round 2 does not
    root = _generator_project(tmp_path, [MW_LOWER])
    _script(monkeypatch, "C", "CCCCCC")

    result = _run(root, *ONE_CALL, "--n-rounds", "2")

    assert result.exit_code == 0, result.output
    output = " ".join(result.output.split())
    assert "Best compound: C (score 16.04, round 1, from s0 by eos9taz; input s0)" in (
        output
    )
    assert "Round 1: best 16.04 from s0 (eos9taz), improved from 46.07" in output
    assert "Round 2: best 86.18 from s1 (eos9taz), no improvement on 16.04" in output
    assert "The run ended because it reached its 2 round(s), after 0.0 min." in output
    assert "INFO" not in output  # times and levels are for --verbose


def test_the_results_are_saved_after_every_round(tmp_path, monkeypatch):
    root = _generator_project(tmp_path, [MW_LOWER])
    seen = []

    def look():  # while round 2 runs
        for name in ("compounds", "summary"):
            seen.append(pd.read_csv(_run_dir(root) / f"{name}.csv"))

    steps = _script(monkeypatch, "C", "CCCCCC")
    first = FakeHubModel.run

    def run(self, smiles_list):
        if len(steps) == 1:
            look()
        return first(self, smiles_list)

    monkeypatch.setattr(FakeHubModel, "run", run)
    result = _run(root, *ONE_CALL, "--n-rounds", "2")

    assert result.exit_code == 0, result.output
    compounds, summary = seen
    assert compounds["smiles"].tolist() == ["C"]
    assert summary["round"].tolist() == [0, 1]
    assert f"Results, saved after every round: {_run_dir(root)}" in result.output


def test_run_help_shows_every_setting_with_its_default():
    result = CliRunner().invoke(cli, ["run", "--help"], terminal_width=200)

    lines = result.output.splitlines()
    for field in dataclasses.fields(Settings):
        option = f"--{field.name.replace('_', '-')} "
        [line] = [line for line in lines if line.strip().startswith(option)]
        assert line.endswith(f"[default: {field.default}]")


def test_a_setting_out_of_range_is_refused_before_anything_runs(tmp_path):
    root = _inputs(tmp_path)

    result = _run(root, "--top-compounds", "0")

    assert result.exit_code == 1
    assert "top-compounds must be at least 1, got 0" in result.output
    assert not list((root / "runs").iterdir())


#: One new seed per round and nothing repeated: with one sampler, one call a round.
ONE_CALL = ["--new-seeds", "1", "--max-pairs", "0"]


def _generator_project(tmp_path, annotators=(MW_HIGHER,)):
    root = _inputs(tmp_path, list(annotators))
    _samplers(root, "eos9taz")  # one model call per round
    return root


def _three_rounds(root):
    return _run(root, *ONE_CALL, "--n-rounds", "3")


def _resume(root, *args):
    return CliRunner().invoke(cli, ["resume", "-p", str(root), *args])


def _status(root):
    return json.loads((_run_dir(root) / "inputs.json").read_text())["run"]["status"]


def _same_results(here, there):
    """Two runs' folders hold the same tables, to the last digit (but for times)."""
    names = sorted(p.name for p in here.glob("*.csv"))
    assert names == sorted(p.name for p in there.glob("*.csv"))
    for name in names:
        one, other = (
            pd.read_csv(folder / name, float_precision="round_trip").drop(
                columns="seconds", errors="ignore"
            )
            for folder in (here, there)
        )
        pd.testing.assert_frame_equal(one, other, check_exact=True)


def test_a_stopped_run_resumes_to_what_an_uninterrupted_run_gives(
    tmp_path, monkeypatch
):
    whole = _generator_project(tmp_path / "whole")
    _script(monkeypatch, *HEAVIER)
    assert _three_rounds(whole).exit_code == 0
    root = _generator_project(tmp_path / "stopped")
    _script(monkeypatch, *HEAVIER[:2], KeyboardInterrupt())

    stopped = _three_rounds(root)

    assert stopped.exit_code == 0, stopped.output
    run_id = _run_dir(root).name.rsplit("_", 1)[-1]
    assert f"Continue it with `chemsampler resume {run_id}`" in stopped.output
    assert _status(root) == "stopped"
    assert not (_run_dir(root) / "run.lock").exists()
    left = _script(monkeypatch, HEAVIER[2])

    resumed = _resume(root, run_id)

    assert resumed.exit_code == 0, resumed.output
    where = "rounds 1-2 done, continuing with round 3 of 3"
    assert f"Resuming {run_id}: {where}." in resumed.output
    assert "Round 3: best" in resumed.output  # those done are not told again
    assert "Round 2" not in resumed.output and "Round 0" not in resumed.output
    assert left == []  # only round 3 ran a model
    assert _status(root) == "finished"
    _same_results(_run_dir(whole), _run_dir(root))


def test_resume_uses_the_inputs_the_run_started_with(tmp_path, monkeypatch):
    root = _generator_project(tmp_path)
    _script(monkeypatch, HEAVIER[0], KeyboardInterrupt())
    _three_rounds(root)
    _write_csv(root / "input" / "annotators.csv", ANNOTATOR_HEADER, [QED])
    _script(monkeypatch, *HEAVIER[1:])

    result = _resume(root, _run_dir(root).name)

    assert result.exit_code == 0, result.output
    assert "mw" in pd.read_csv(_run_dir(root) / "round3.csv").columns


def test_sigterm_stops_a_run_as_ctrl_c_does(tmp_path, monkeypatch):
    import os
    import signal

    root = _generator_project(tmp_path)
    _script(monkeypatch, HEAVIER[0], lambda: os.kill(os.getpid(), signal.SIGTERM))

    result = _three_rounds(root)

    assert result.exit_code == 0, result.output
    assert "Partial results written" in result.output
    assert _status(root) == "stopped"
    assert pd.read_csv(_run_dir(root) / "summary.csv")["round"].tolist() == [0, 1]


def test_a_failed_run_can_be_resumed_once_fixed(tmp_path, monkeypatch):
    root = _generator_project(tmp_path)
    _script(monkeypatch, HEAVIER[0], RuntimeError("eos9taz: out of memory"))

    failed = _three_rounds(root)

    assert failed.exit_code == 1
    assert "Once fixed, continue it with `chemsampler resume" in failed.output
    assert _status(root) == "failed"
    _script(monkeypatch, *HEAVIER[1:])
    assert _resume(root).exit_code == 0
    assert _status(root) == "finished"


def test_a_finished_run_is_not_run_again(tmp_path, monkeypatch):
    root = _generator_project(tmp_path)
    _script(monkeypatch, *HEAVIER)
    _three_rounds(root)
    _script(monkeypatch)  # any model call would fail

    result = _resume(root)

    assert result.exit_code == 0, result.output
    assert "already finished" in result.output


def test_a_finished_run_given_more_rounds_is_as_one_that_had_them(
    tmp_path, monkeypatch
):
    whole = _generator_project(tmp_path / "whole")
    _script(monkeypatch, *HEAVIER)
    _three_rounds(whole)
    root = _generator_project(tmp_path / "short")
    left = _script(monkeypatch, *HEAVIER)
    _run(root, *ONE_CALL, "--n-rounds", "2")
    run_id = _run_dir(root).name.rsplit("_", 1)[-1]

    again = _resume(root)
    enough = _resume(root, "--n-rounds", "2")

    assert f"`chemsampler resume {run_id} --n-rounds 7`" in again.output
    assert enough.exit_code == 1 and "already did 2 round(s)" in enough.output
    assert len(left) == 1  # neither ran a model

    longer = _resume(root, run_id, "--n-rounds", "3")

    assert longer.exit_code == 0, longer.output
    assert "rounds 1-2 done, continuing with round 3 of 3" in longer.output
    assert left == []
    _same_results(_run_dir(whole), _run_dir(root))
    assert _record(root)["run"]["n_rounds"] == 3 and _status(root) == "finished"


def test_a_run_that_ended_without_improvement_can_go_on(tmp_path, monkeypatch):
    root = _generator_project(tmp_path)
    _script(monkeypatch, "CCCC", "CC", "C", "CCCCC")
    limits = ["--n-rounds", "5", "--max-stale-rounds", "1"]
    assert "1 round(s) in a row brought" in _run(root, *ONE_CALL, *limits).output

    hint = _resume(root).output
    rounds_only = _resume(root, "--n-rounds", "9")
    too_few = _resume(root, "--max-stale-rounds", "1")
    wrong = _resume(root, "--max-stale-rounds", "-1")

    assert "--max-stale-rounds 4`" in hint and "--n-rounds" not in hint
    for refused in (rounds_only, too_few):
        assert refused.exit_code == 1
        assert "already had 1 round(s) in a row without" in refused.output
    assert "max-stale-rounds must be at least 0" in wrong.output
    assert _record(root)["run"]["max_stale_rounds"] == 1  # nothing was changed

    result = _resume(root, "--max-stale-rounds", "2")

    assert result.exit_code == 0, result.output
    assert "2 round(s) in a row brought no improvement" in result.output
    assert not (_run_dir(root) / "round4.csv").exists()


def test_a_run_that_met_its_cutoff_does_not_go_on(tmp_path, monkeypatch):
    root = _generator_project(tmp_path, [[*MW_HIGHER[:3], "50", *MW_HIGHER[4:]]])
    _script(monkeypatch, HEAVIER[0])
    assert "meets the cutoff" in _three_rounds(root).output

    assert "To go on" not in _resume(root).output
    result = _resume(root, "--n-rounds", "9")

    assert result.exit_code == 1
    assert "a compound met the cutoff or nothing was left" in result.output


def test_a_wrong_id_lists_the_runs_there_are(tmp_path, monkeypatch):
    root = _generator_project(tmp_path)
    assert "there are none in" in _resume(root, "abc").output
    _script(monkeypatch, *HEAVIER, HEAVIER[0], KeyboardInterrupt())
    _three_rounds(root)
    _three_rounds(root)
    second, first = runs.list_runs(root / "runs")[::-1]
    record = json.loads((second / "inputs.json").read_text())
    record["run"]["status"] = "running"  # as a killed run is left
    (second / "inputs.json").write_text(json.dumps(record))

    result = _resume(root, "abc")

    assert result.exit_code == 1
    assert result.output.splitlines()[1:] == [
        f"  {second.name[-6:]}  stopped, 1 of 3 rounds, best 58.12",
        f"  {first.name[-6:]}  finished, 3 of 3 rounds, best 86.18",
    ]


@pytest.mark.parametrize("finished", [False, True])
def test_resume_refuses_a_run_made_with_modes(tmp_path, monkeypatch, finished):
    root = _generator_project(tmp_path)
    _script(monkeypatch, *(HEAVIER if finished else [HEAVIER[0], KeyboardInterrupt()]))
    _three_rounds(root)
    record_file = _run_dir(root) / "inputs.json"
    record = json.loads(record_file.read_text())
    record["run"]["mode"] = "sequential"  # as every run before one primary says
    record_file.write_text(json.dumps(record))
    _script(monkeypatch)  # any model call would fail

    result = _resume(root)

    if finished:  # nothing to continue: it says so, as before
        assert result.exit_code == 0, result.output
        assert "already finished" in result.output
    else:
        assert result.exit_code == 1
        assert "made by an older chemsampler, before runs had one primary" in (
            result.output
        )


def test_resume_explains_what_it_cannot_resume(tmp_path, monkeypatch):
    root = _generator_project(tmp_path)
    assert "no runs in" in _resume(root).output
    old = root / "runs" / "2026-01-01_00-00-00"
    old.mkdir()
    (old / "inputs.json").write_text(json.dumps({"run": {"mode": "weighted"}}))

    result = _resume(root)

    assert result.exit_code == 1
    assert "made before chemsampler could resume runs" in result.output


def test_resume_refuses_a_run_still_going_here(tmp_path, monkeypatch):
    import os
    import socket

    root = _generator_project(tmp_path)
    _script(monkeypatch, HEAVIER[0], KeyboardInterrupt())
    _three_rounds(root)
    lock = _run_dir(root) / "run.lock"
    held = {"host": socket.gethostname(), "pid": os.getpid(), "job": None}
    lock.write_text(json.dumps(held))

    result = _resume(root)

    assert result.exit_code == 1
    assert "still going on this machine" in result.output
    assert json.loads(lock.read_text()) == held


@pytest.mark.parametrize("model", ["eos9taz", "eos8nyg"])
def test_one_sampler_of_either_kind_is_enough(tmp_path, model):
    root = _inputs(tmp_path)
    _samplers(root, model)

    result = _run(root)

    assert result.exit_code == 0, result.output
    round1 = pd.read_csv(_run_dir(root) / "round1.csv")
    assert round1["source"].tolist() == [model]


# --- annotate -----------------------------------------------------------------------


# --- the seed (input/seeds.csv) and the Tanimoto annotator ---------------------------

TANIMOTO = ["rdkit", "tanimoto", "", "0.5", "higher", "guard-rail"]


def _seed(root, text):
    (root / "input" / "seeds.csv").write_text(text)


def _run_from_csv(root, *args):
    """A run that takes its seeds from input/seeds.csv, if anything."""
    return CliRunner().invoke(
        cli, ["run", "--local", "-p", str(root), "--n-rounds", "1", *args]
    )


def _record(root):
    return json.loads((_run_dir(root) / "inputs.json").read_text())


def test_the_seed_comes_from_smiles_csv(tmp_path):
    root = _inputs(tmp_path)
    _seed(root, "smiles\nCCO\n")

    result = _run_from_csv(root)

    assert result.exit_code == 0, result.output
    assert _record(root)["run"]["seeds"] == {"s0": "CCO"}
    assert (_run_dir(root) / "input" / "seeds.csv").read_text() == "smiles\nCCO\n"
    assert pd.read_csv(_run_dir(root) / "round0.csv")["smiles"].tolist() == ["CCO"]


def test_seed_smiles_wins_over_smiles_csv(tmp_path):
    root = _inputs(tmp_path)
    _seed(root, "smiles\nCCC\n")

    result = _run(root)  # --seed-smiles CCO

    assert result.exit_code == 0, result.output
    assert "--seed-smiles given: ignoring input/seeds.csv" in result.output
    assert _record(root)["run"]["seeds"] == {"s0": "CCO"}


@pytest.mark.parametrize(
    "text, message",
    [
        ("smiles\nCCO\nCCC\nOCC\n", "rows 1 and 3 are the same molecule"),
        # two tautomers: different SMILES, one InChIKey
        ("smiles\nOc1ccccn1\nO=c1cccc[nH]1\n", "rows 1 and 2 are the same molecule"),
        ("smiles\n", "seeds.csv has no molecule"),
        ("smiles\nCCO\nnot-a-molecule\n", "row 2: RDKit cannot read the SMILES"),
        ("smiles\nCCO CCN\n", "row 1: RDKit cannot read the SMILES 'CCO CCN'"),
        ("seed\nCCO\n", "seeds.csv"),
    ],
)
def test_a_bad_input_csv_is_refused(tmp_path, text, message):
    root = _inputs(tmp_path)
    _seed(root, text)

    result = _run_from_csv(root)

    assert result.exit_code == 1
    assert message in result.output
    assert not (root / "runs").exists() or not any((root / "runs").iterdir())


def test_a_tanimoto_guard_rail_through_the_cli(tmp_path):
    root = _inputs(tmp_path, [QED, TANIMOTO])
    _seed(root, "smiles\nCCO\n")

    result = _run_from_csv(root)

    assert result.exit_code == 0, result.output
    round0 = pd.read_csv(_run_dir(root) / "round0.csv")
    assert round0["tanimoto"].tolist() == [1.0]
    round1 = pd.read_csv(_run_dir(root) / "round1.csv")  # CCN, 0.333 to CCO
    assert round1["tanimoto"].tolist() == [round1["tanimoto_to_seed"][0]]
    assert round1["guardrails_satisfied"].tolist() == [False]


def test_all_seeds_share_each_round_and_tanimoto_looks_at_all_of_them(tmp_path):
    root = _inputs(tmp_path, [QED, TANIMOTO])
    _seed(root, "smiles\nCCO\nc1ccccc1\n")

    result = _run_from_csv(root)

    assert result.exit_code == 0, result.output
    assert _record(root)["run"]["seeds"] == {"s0": "CCO", "s1": "c1ccccc1"}
    folder = _run_dir(root)
    round0 = pd.read_csv(folder / "round0.csv")
    assert round0["smiles"].tolist() == ["CCO", "c1ccccc1"]
    assert round0["seed"].tolist() == ["s0", "s1"]
    # the same candidate (CCN) from each seed: near s0, whichever it came from
    round1 = pd.read_csv(folder / "round1.csv")
    assert round1[["smiles", "seed"]].values.tolist() == [["CCN", "s0"], ["CCN", "s1"]]
    assert round1["nearest_seed"].tolist() == ["s0", "s0"]
    assert round1["tanimoto"].tolist() == [round1["tanimoto_to_seed"][0]] * 2
    assert round1["tanimoto_to_seed"][1] == 0.0
    assert pd.read_csv(folder / "summary.csv")["round"].tolist() == [0, 1]


def test_a_run_of_two_seeds_resumes_in_the_round_it_was_in(tmp_path, monkeypatch):
    root = _generator_project(tmp_path)
    _seed(root, "smiles\nCCO\nCCN\n")
    # round 1 for both inputs, then Ctrl-C on round 2's second new seed
    _script(monkeypatch, "CCCC", "CCCCC", "CCCCCC", KeyboardInterrupt())

    two_seeds = ["--new-seeds", "2", "--max-pairs", "0"]
    stopped = _run_from_csv(root, *two_seeds, "--n-rounds", "2")

    assert stopped.exit_code == 0, stopped.output
    assert f"Partial results written to {_run_dir(root)}" in stopped.output
    assert _status(root) == "stopped"
    summary = pd.read_csv(_run_dir(root) / "summary.csv")
    assert summary["round"].tolist() == [0, 1]
    before = (_run_dir(root) / "round1.csv").read_text()
    calls = _script(monkeypatch, "CCCCCC", "CCCCCCC")

    resumed = _resume(root)

    assert resumed.exit_code == 0, resumed.output
    assert calls == []  # round 2 only, whole: once per seed
    assert _status(root) == "finished"
    assert (_run_dir(root) / "round1.csv").read_text() == before
    summary = pd.read_csv(_run_dir(root) / "summary.csv")
    assert summary["seed"].tolist() == ["s0", "s1", "s3"]


def test_resume_refuses_a_run_made_before_samplers(tmp_path):
    root = _inputs(tmp_path)
    assert _run(root).exit_code == 0
    record = _record(root)
    record["run"]["status"] = "stopped"
    record["generators"] = record.pop("samplers")
    (_run_dir(root) / "inputs.json").write_text(json.dumps(record))

    result = _resume(root)

    assert result.exit_code == 1
    assert "were one list of samplers: start it again" in result.output


def test_a_local_run_and_its_resume_say_that_they_may_be_slow(tmp_path, monkeypatch):
    root = _generator_project(tmp_path)
    _script(monkeypatch, "CCCC", KeyboardInterrupt())

    stopped = _run(root, *ONE_CALL, "--n-rounds", "2")
    _script(monkeypatch, "CCCCC")
    resumed = _resume(root)

    for result in (stopped, resumed):
        assert result.exit_code == 0, result.output
        assert result.output.count("so this may be slow") == 1
        assert "set up a cluster" in result.output


def test_a_sampler_that_proposes_nothing_is_reported_only_with_verbose(
    tmp_path, monkeypatch
):
    root = _generator_project(tmp_path)

    _script(monkeypatch, None)
    quiet = _run(root)
    _script(monkeypatch, None)
    verbose = _run(root, "--verbose")

    assert quiet.exit_code == 0 and verbose.exit_code == 0, verbose.output
    assert "contributed 0" not in " ".join(quiet.output.split())
    assert "eos9taz on s0: contributed 0" in " ".join(verbose.output.split())


def test_resume_refuses_a_run_made_before_pairs(tmp_path, monkeypatch):
    root = _generator_project(tmp_path)
    _script(monkeypatch, HEAVIER[0], KeyboardInterrupt())
    _three_rounds(root)
    record = _record(root)
    del record["run"]["max_pairs"]
    (_run_dir(root) / "inputs.json").write_text(json.dumps(record))

    result = _resume(root)

    assert result.exit_code == 1
    assert "before runs rated seed-sampler pairs: start it again" in result.output


def test_resume_refuses_a_run_that_climbed_its_seeds_in_turn(tmp_path):
    root = _inputs(tmp_path)
    assert _run(root).exit_code == 0
    record = _record(root)
    record["run"]["status"] = "stopped"
    record["run"]["seeds"] = ["CCO"]
    (_run_dir(root) / "inputs.json").write_text(json.dumps(record))

    result = _resume(root)

    assert result.exit_code == 1
    assert "before all seeds shared each round: start it again" in result.output


@pytest.mark.parametrize(
    "option", ["--tanimoto-cutoff", "--tanimoto-direction", "--original-seed-smiles"]
)
def test_the_tanimoto_options_are_gone(tmp_path, option):
    result = _run(_inputs(tmp_path), option, "0.5")

    assert result.exit_code == 2
    assert "No such option" in result.output


def test_a_stopped_run_with_a_tanimoto_annotator_resumes(tmp_path, monkeypatch):
    tanimoto = ["rdkit", "tanimoto", "", "0", "higher", "guard-rail"]
    whole = _generator_project(tmp_path / "whole", [MW_HIGHER, tanimoto])
    _script(monkeypatch, *HEAVIER)
    assert _three_rounds(whole).exit_code == 0
    root = _generator_project(tmp_path / "stopped", [MW_HIGHER, tanimoto])
    _script(monkeypatch, *HEAVIER[:2], KeyboardInterrupt())
    assert _three_rounds(root).exit_code == 0
    _script(monkeypatch, HEAVIER[2])

    resumed = _resume(root)

    assert resumed.exit_code == 0, resumed.output
    _same_results(_run_dir(whole), _run_dir(root))


@pytest.mark.parametrize(
    "key, value",
    [
        ("tanimoto_cutoff", 0.3),
        ("original_seed_smiles", "CCO"),
        ("max_seed_tanimoto", 1.0),
    ],
)
def test_resume_refuses_a_run_made_with_the_removed_options(
    tmp_path, monkeypatch, key, value
):
    root = _generator_project(tmp_path)
    _script(monkeypatch, HEAVIER[0], KeyboardInterrupt())
    _three_rounds(root)
    record = _record(root)
    record["run"][key] = value
    (_run_dir(root) / "inputs.json").write_text(json.dumps(record))

    result = _resume(root)

    assert result.exit_code == 1
    assert "made by an older chemsampler" in result.output


def test_annotate_measures_tanimoto_against_the_seed(tmp_path):
    root = _inputs(
        tmp_path, [QED, ["rdkit", "tanimoto", "", "0.2", "higher", "guard-rail"]]
    )
    _seed(root, "smiles\nCCO\n")

    result = _annotate("-p", str(root), "--smiles", "CO")

    assert result.exit_code == 0, result.output
    assert "tanimoto [guard-rail] (>= 0.2): 0.2857142857142857" in result.output
    assert "guard-rails all satisfied" in result.output


def test_annotate_without_a_seed_leaves_tanimoto_out(tmp_path):
    root = _inputs(tmp_path, [QED, TANIMOTO])

    result = _annotate("-p", str(root), "--smiles", "CO")

    assert result.exit_code == 0, result.output
    assert "tanimoto [guard-rail] (>= 0.5): needs a seed" in result.output
    assert "primary cutoff satisfied" in result.output


def test_annotate_a_single_tanimoto_uses_the_project_seed(tmp_path):
    root = _inputs(tmp_path)
    args = ["-p", str(root), "--source", "rdkit", "--model", "tanimoto"]

    without = _annotate(*args, "--smiles", "CO")
    _seed(root, "smiles\nCCO\n")
    seeded = _annotate(*args, "--smiles", "CO")

    assert without.exit_code == 1
    assert "tanimoto compares molecules with the seeds" in without.output
    assert seeded.exit_code == 0, seeded.output
    assert "tanimoto: 0.2857142857142857" in seeded.output


def test_annotate_gives_the_tanimoto_to_the_nearest_seed(tmp_path):
    root = _inputs(
        tmp_path, [QED, ["rdkit", "tanimoto", "", "0.2", "higher", "guard-rail"]]
    )
    _seed(root, "smiles\nCCO\nCO\n")
    single = ["-p", str(root), "--source", "rdkit", "--model", "tanimoto"]

    result = _annotate("-p", str(root), "--smiles", "CO")
    one_model = _annotate(*single, "--smiles", "CO")

    assert result.exit_code == 0, result.output
    line = "tanimoto [guard-rail] (>= 0.2): 1.0 (nearest seed: s1)"
    assert line in result.output
    assert "guard-rails all satisfied" in result.output
    assert one_model.exit_code == 0, one_model.output
    assert "tanimoto: 1.0 (nearest seed: s1)" in one_model.output


def _annotate(*args):
    return CliRunner().invoke(cli, ["annotate", *args])


def test_annotate_prints_values_priorities_and_the_cutoff_summary(tmp_path):
    root = _inputs(
        tmp_path, [QED, ["rdkit", "mw", "", "0-1000", "range", "guard-rail"]]
    )

    result = _annotate("-p", str(root), "--smiles", "CCO")

    assert result.exit_code == 0, result.output
    assert "qed [primary] (>= 0)" in result.output
    assert "mw [guard-rail] (0-1000)" in result.output
    assert "primary cutoff satisfied" in result.output
    assert "guard-rails all satisfied" in result.output


def test_annotate_reports_a_broken_guard_rail(tmp_path):
    root = _inputs(
        tmp_path, [QED, ["rdkit", "mw", "", "250-450", "range", "guard-rail"]]
    )

    result = _annotate("-p", str(root), "--smiles", "CCO")

    assert "guard-rails NOT all satisfied" in result.output


def test_annotate_needs_only_the_annotators(tmp_path):
    root = _inputs(tmp_path)
    (root / "input" / "samplers.csv").unlink()

    result = _annotate("-p", str(root), "--smiles", "CCO")

    assert result.exit_code == 0, result.output


def test_annotate_a_single_in_house_model_needs_no_project(
    tmp_path, store_root, monkeypatch
):
    monkeypatch.chdir(tmp_path)

    result = _annotate("--source", "rdkit", "--model", "mw", "--smiles", "CCO")

    assert result.exit_code == 0, result.output
    assert "mw: 46.069" in result.output
    assert "cutoff" not in result.output


def test_annotate_a_single_hub_model_needs_its_version(tmp_path):
    root = _inputs(tmp_path)

    result = CliRunner().invoke(
        cli,
        ["annotate", "-p", str(root), "--source", "ersilia", "--model", "eos4zfy"]
        + ["--smiles", "CCO"],
    )

    assert result.exit_code == 1
    assert "eos4zfy has no version: give its major version, e.g. v1" in result.output


def test_annotate_a_single_hub_model_runs_its_image(tmp_path, store_root, monkeypatch):
    from chemsampler.hub.client import HubModel

    monkeypatch.setattr("chemsampler.models.hub_annotator.HubModel", HubModel)
    root = _inputs(tmp_path)  # eos8nyg and eos9taz are fetched, eos4zfy is not
    command = ["annotate", "-p", str(root), "--source", "ersilia"]
    command += ["--model", "eos4zfy@v1", "--smiles", "CCO"]

    missing = CliRunner().invoke(cli, command)
    _fetch(store_root / "sif", "eos4zfy")
    found = CliRunner().invoke(cli, command)

    assert missing.exit_code == 1
    assert f"no image in {store_root / 'sif'} for eos4zfy v1" in missing.output
    assert "run `chemsampler fetch --local eos4zfy@v1`" in missing.output
    assert found.exit_code == 0, found.output
    assert "eos4zfy: 1.0" in found.output


def test_annotate_requires_smiles(tmp_path):
    root = _inputs(tmp_path)

    result = _annotate("-p", str(root))

    assert result.exit_code != 0
    assert "--smiles" in result.output


def test_annotate_reports_errors_in_red_and_exits_nonzero(tmp_path):
    root = _inputs(tmp_path)
    (root / "input" / "annotators.csv").unlink()

    result = _annotate("-p", str(root), "--smiles", "CCO")

    assert result.exit_code == 1
    assert f"annotators is required: write {root / 'input' / 'annotators.csv'}" in (
        result.output
    )


@pytest.mark.parametrize(
    "args, message",
    [
        (["--source", "rdkit"], "go together"),
        (["--model", "mw"], "go together"),
        ([], "not inside a project"),
    ],
)
def test_annotate_rejects_inconsistent_options(tmp_path, monkeypatch, args, message):
    monkeypatch.chdir(tmp_path)

    result = _annotate("--smiles", "CCO", *args)

    assert result.exit_code == 1
    assert message in result.output


# --- catalog --update --------------------------------------------------------------------------

GENERATOR = catalog.CatalogEntry(
    "samplers", "eos9taz", "MoLeR", "Sampling", "Generation"
)
ANNOTATOR = catalog.CatalogEntry("annotators", "eos4zfy", "MAIP", "Annotation", "")


def _catalog(*entries, built="2026-10-01"):
    return catalog.Catalog(built, "0.1.62", tuple(entries))


def _catalog_update(monkeypatch, outcome):
    def update(*args, **kwargs):
        if isinstance(outcome, Exception):
            raise outcome
        return outcome

    monkeypatch.setattr(catalog, "update_catalog", update)
    return CliRunner().invoke(cli, ["catalog", "--update"])


def test_catalog_update_reports_an_up_to_date_catalog(monkeypatch):
    current = _catalog(GENERATOR, ANNOTATOR)
    outcome = catalog.CatalogUpdate(
        current, current, catalog.CatalogDiff((), ()), False
    )

    result = _catalog_update(monkeypatch, outcome)

    assert result.exit_code == 0, result.output
    assert "Catalog is up to date: 1 samplers, 1 annotators" in result.output
    assert "2026-10-01" in result.output
    assert "Commit" not in result.output


def test_catalog_update_reports_new_and_removed_models(monkeypatch):
    diff = catalog.CatalogDiff(added=(GENERATOR,), removed=(ANNOTATOR,))
    outcome = catalog.CatalogUpdate(
        _catalog(GENERATOR, built="2026-10-29"), _catalog(ANNOTATOR), diff, True
    )

    result = _catalog_update(monkeypatch, outcome)

    assert result.exit_code == 0, result.output
    assert "Catalog updated (was built 2026-10-01)" in result.output
    assert "new samplers: eos9taz (MoLeR)" in result.output
    assert "removed annotators: eos4zfy (MAIP)" in result.output
    assert "Commit" in result.output


def test_catalog_update_creates_a_missing_catalog(monkeypatch):
    diff = catalog.CatalogDiff(added=(GENERATOR,), removed=())
    outcome = catalog.CatalogUpdate(_catalog(GENERATOR), None, diff, True)

    result = _catalog_update(monkeypatch, outcome)

    assert result.exit_code == 0, result.output
    assert "Catalog created" in result.output


def test_catalog_update_fails_cleanly_when_the_hub_cannot_be_reached(monkeypatch):
    result = _catalog_update(
        monkeypatch, RuntimeError("could not query the Ersilia Model Hub")
    )

    assert result.exit_code == 1
    assert "existing catalog was left untouched" in result.output


def test_catalog_update_fails_cleanly_when_the_catalog_cannot_be_written(monkeypatch):
    result = _catalog_update(monkeypatch, PermissionError("read-only file system"))

    assert result.exit_code == 1
    assert (
        "could not write" in result.output and "development checkout" in result.output
    )


def test_catalog_update_writes_the_catalog_file_end_to_end(tmp_path, monkeypatch):
    path = tmp_path / "catalog.csv"
    monkeypatch.setattr(catalog, "CATALOG_PATH", path)

    def hub(*args):
        if args[0] == "--more":
            kind = {"sampling": "Sampling", "annotation": "Annotation"}[args[2]]
            ident = {"sampling": "eos9taz", "annotation": "eos4zfy"}[args[2]]
            return [{"Identifier": ident, "Title": "T", "Task": kind}]
        return {"Subtask": "Generation"}

    monkeypatch.setattr(catalog, "_run_ersilia", hub)

    result = CliRunner().invoke(cli, ["catalog", "--update"])
    again = CliRunner().invoke(cli, ["catalog", "--update"])

    assert result.exit_code == 0 and "Catalog created: 1 samplers" in result.output
    assert [e.identifier for e in catalog.read_catalog(path).entries] == [
        "eos9taz",
        "eos4zfy",
    ]
    assert "up to date" in again.output


# --- a run inside a project ---------------------------------------------------------


def _project(tmp_path, store_root, built=("eos9taz", "eos8nyg")):
    """
    A project, and the machine's store holding the models it uses.

    The project owns the inputs and the results; the images are in the store,
    which is where `fetch --local` puts them.
    """
    root = tmp_path / "proj"
    make_project(root)
    _write_csv(root / "input" / "annotators.csv", ANNOTATOR_HEADER, [QED])
    _fetch(store_root / "sif", *built)
    return root


def test_a_run_in_a_project_writes_a_dated_round_folder(
    tmp_path, store_root, monkeypatch
):
    root = _project(tmp_path, store_root)
    monkeypatch.chdir(root)

    result = CliRunner().invoke(
        cli, ["run", "--local", "--seed-smiles", "CCO", "--n-rounds", "1"]
    )

    assert result.exit_code == 0, result.output
    runs = list((root / "runs").iterdir())
    assert len(runs) == 1
    assert re.fullmatch(
        r"\d{4}-\d{2}-\d{2}_\d{2}-\d{2}-\d{2}_[0-9a-f]{6}", runs[0].name
    )
    assert (runs[0] / "summary.csv").exists() and (runs[0] / "round1.csv").exists()


def test_a_run_saves_what_it_resolved_next_to_its_results(
    tmp_path, store_root, monkeypatch
):
    root = _project(tmp_path, store_root)
    monkeypatch.chdir(root)

    result = CliRunner().invoke(
        cli, ["run", "--local", "--seed-smiles", "CCO", "--n-rounds", "1"]
    )

    assert result.exit_code == 0, result.output
    [round_dir] = list((root / "runs").iterdir())
    saved = json.loads((round_dir / "inputs.json").read_text())
    assert [m["model"] for m in saved["samplers"]] == ["eos9taz", "eos8nyg"]
    assert saved["annotators"] == [
        {
            "model": "qed",
            "version": None,
            "cutoff": 0.0,
            "direction": "higher",
            "priority": "primary",
        }
    ]
    # which images ran is recorded too: the exact release and the file's sha256
    assert saved["images"]["eos9taz"] == {
        "image": "eos9taz_v1.sif",
        "tag": "v1.0.0",
        "sha256": "sha-eos9taz-v1.0.0",
    }
    assert "path_to_envs" not in saved


def test_two_runs_in_a_row_get_separate_folders(tmp_path, store_root, monkeypatch):
    root = _project(tmp_path, store_root)
    monkeypatch.chdir(root)
    command = ["run", "--local", "--seed-smiles", "CCO", "--n-rounds", "1"]

    first = CliRunner().invoke(cli, command)
    second = CliRunner().invoke(cli, command)

    assert first.exit_code == 0 and second.exit_code == 0, second.output
    assert len(list((root / "runs").iterdir())) == 2


def test_a_model_without_an_image_says_to_run_fetch(tmp_path, store_root, monkeypatch):
    root = _project(tmp_path, store_root, built=["eos9taz"])  # eos8nyg: no image
    monkeypatch.chdir(root)

    result = CliRunner().invoke(cli, ["run", "--local", "--seed-smiles", "CCO"])

    assert result.exit_code == 1
    assert "chemsampler fetch" in result.output


# --- fetch ----------------------------------------------------------------------------


@pytest.fixture
def fetched(monkeypatch):
    """Replace the downloads, recording what fetch asked for; `status` sets the outcome."""
    from chemsampler.hub import sif

    seen = {"status": {}}

    def fake_fetch_images(versions, folder, *, force=False, **kwargs):
        seen.update(versions=dict(versions), folder=Path(folder), force=force)
        return [
            sif.Fetched(m, v, seen["status"].get(m, "downloaded"), "v1.0.3")
            for m, v in versions.items()
        ]

    monkeypatch.setattr(sif, "fetch_images", fake_fetch_images)
    return seen


def test_fetch_local_downloads_into_the_store_s_sif_folder(
    tmp_path, store_root, fetched
):
    root = _inputs(tmp_path, version="v1")

    result = _fetch_ids(root, "--local", "-f")

    assert result.exit_code == 0, result.output
    assert fetched["folder"] == store_root / "sif"
    assert fetched["versions"] == {"eos9taz": "v1", "eos8nyg": "v1"}
    assert f"into {store_root / 'sif'}" in result.output
    assert "eos9taz v1: downloaded (v1.0.3)" in result.output
    assert "All images are ready." in result.output


def test_fetch_goes_to_the_cluster_by_default(tmp_path, fetched):
    root = _inputs(tmp_path, version="v1")

    result = _fetch_ids(root, "-f")

    assert result.exit_code == 1  # no config.json in the test store
    assert "or pass --local" in result.output and "versions" not in fetched


def test_plain_fetch_gets_everything_listed_without_asking(tmp_path, fetched):
    root = _inputs(
        tmp_path,
        [QED, ["rdkit", "tanimoto", "", "0.4", "higher", "guard-rail"]],
        version="v1",
    )

    result = _fetch_ids(root, "--local")

    assert result.exit_code == 0, result.output
    assert "2 model(s) (eos9taz v1, eos8nyg v1) for this machine" in result.output
    assert fetched["versions"] == {"eos9taz": "v1", "eos8nyg": "v1"}
    assert fetched["force"] is False  # only -f replaces rebuilt images


def test_fetch_refuses_versions_that_are_not_a_major_one(tmp_path, fetched):
    root = _inputs(tmp_path, version="v1.0.0")

    listed = _fetch_ids(root, "--local", "-f")
    bare = _fetch_ids(root, "eos9p57", "--local", "-f")
    tag = _fetch_ids(root, "eos9p57@v1.0.0", "--local", "-f")

    assert listed.exit_code == 1
    assert "eos9taz version 'v1.0.0': give its major version" in listed.output
    assert bare.exit_code == 1 and "e.g. eos9p57@v1 (got None)" in bare.output
    assert tag.exit_code == 1 and "(got 'v1.0.0')" in tag.output
    assert "versions" not in fetched


@pytest.mark.parametrize("name", ["rdkit", "mw", "qed", "tanimoto"])
def test_fetch_refuses_rdkit_names(tmp_path, fetched, name):
    root = _inputs(tmp_path, version="v1")

    result = _fetch_ids(root, "eos9p57@v1", name, "--local", "-f")

    assert result.exit_code == 1
    assert f"{name}: nothing to fetch" in result.output
    assert "versions" not in fetched


def test_fetch_says_which_images_failed_or_are_older(tmp_path, fetched):
    root = _inputs(tmp_path, version="v1")
    fetched["status"] = {"eos9taz": "failed", "eos8nyg": "stale"}

    failed = _fetch_ids(root, "--local", "-f")
    fetched["status"] = {"eos8nyg": "stale"}
    stale = _fetch_ids(root, "--local", "-f")

    assert failed.exit_code == 1 and "1 image(s) failed: eos9taz" in failed.output
    assert stale.exit_code == 0 and "older than models-sif" in stale.output
    assert fetched["force"] is True  # -f also replaces rebuilt images


# --- fetch with model ids ----------------------------------------------------------


def _fetch_ids(root, *args):
    return CliRunner().invoke(cli, ["fetch", "-p", str(root), *args])


def test_fetch_ids_gets_those_models_and_leaves_the_project_alone(tmp_path, fetched):
    root = _inputs(tmp_path, version="v1")
    before = {p.name: p.read_text() for p in (root / "input").iterdir()}

    several = _fetch_ids(root, "eos9p57@v1,eos1bgt@v1", "eos4zfy@v2", "--local")

    assert several.exit_code == 0, several.output
    assert fetched["versions"] == {"eos9p57": "v1", "eos1bgt": "v1", "eos4zfy": "v2"}
    assert {p.name: p.read_text() for p in (root / "input").iterdir()} == before


def test_fetch_ids_needs_no_project_nor_a_sampler(tmp_path, monkeypatch, fetched):
    monkeypatch.chdir(tmp_path)

    result = CliRunner().invoke(cli, ["fetch", "eos4zfy@v1", "--local"])

    assert result.exit_code == 0, result.output
    assert fetched["versions"] == {"eos4zfy": "v1"}


@pytest.mark.parametrize(
    "ids, message",
    [
        (["eos9p57@v1", "eos0xxx@v1"], "eos0xxx is not a sampler or an annotator"),
        (["eos9p57@v1", "eos9p57@v2"], "eos9p57 is named at two versions"),
        (["eos9p57@v1", "eos1d7r@v1"], "not meant to be used in chemsampler"),
    ],
)
def test_fetch_refuses_ids_it_cannot_use(tmp_path, fetched, ids, message):
    root = _inputs(tmp_path, version="v1")

    result = _fetch_ids(root, *ids, "--local")

    assert result.exit_code == 1
    assert message in result.output
    assert "versions" not in fetched


def test_fetch_says_what_is_there_and_what_it_will_download(
    tmp_path, store_root, fake_images, monkeypatch
):
    from chemsampler.hub import sif

    fake_images("eos9taz", "eos8nyg")
    etag = sif.read_record(store_root / "sif", "eos9taz_v1.sif")["etag"]
    found = {
        "eos9taz_v1.sif": sif.Remote(etag, 1),
        "eos8nyg_v1.sif": sif.Remote("rebuilt", 2_000_000_000),
        "eos9p57_v1.sif": sif.Remote("new", 400_000_000),
    }
    monkeypatch.setattr(sif, "remote", found.get)
    monkeypatch.setattr(sif, "run_here", None)
    said = []

    def nothing(download, todo):  # the downloads themselves are not under test
        return [sif.Fetched(m, v, "downloaded") for m, v, *_ in todo]

    names = ("eos9taz", "eos8nyg", "eos9p57", "eos4zfy")
    for force in (False, True):
        sif.fetch_images(
            dict.fromkeys(names, "v1"),
            store_root / "sif",
            map_=nothing,
            force=force,
            tell=said.append,
        )

    assert said == [
        "2 already there (1 rebuilt since), 1 to download (0.40 GB), 1 not available",
        "1 already there, 2 to download (2.40 GB), 1 not available",
    ]


def test_fetch_does_not_touch_the_store_when_the_inputs_are_wrong(
    tmp_path, store_root, fetched
):
    root = _inputs(tmp_path, fetched=False, version="v1")
    (root / "input" / "samplers.csv").unlink()

    result = _fetch_ids(root, "--local", "-f")

    assert result.exit_code == 1
    assert "versions" not in fetched and not store_root.exists()


# --- the project a command works on -------------------------------------------------

#: What each command needs besides the project to succeed here (fakes, rdkit).
NEEDS_A_PROJECT = {
    "fetch": ["--local"],
    "run": ["--local", "--seed-smiles", "CCO", "--n-rounds", "1"],
    "annotate": ["--smiles", "CCO"],
}


@pytest.mark.parametrize("command", NEEDS_A_PROJECT)
def test_outside_a_project_a_command_says_to_create_one(
    tmp_path, monkeypatch, fetched, command
):
    monkeypatch.chdir(tmp_path)

    result = CliRunner().invoke(cli, [command, *NEEDS_A_PROJECT[command]])

    assert result.exit_code == 1
    assert "not inside a project" in result.output
    assert "chemsampler init" in result.output
    assert "plan" not in fetched


@pytest.mark.parametrize("inside", ["", "input"], ids=["root", "subfolder"])
@pytest.mark.parametrize("command", NEEDS_A_PROJECT)
def test_path_names_the_project_from_anywhere(
    tmp_path, monkeypatch, fetched, command, inside
):
    root = _inputs(tmp_path, version="v1")
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    monkeypatch.chdir(elsewhere)

    result = CliRunner().invoke(
        cli, [command, "-p", str(root / inside), *NEEDS_A_PROJECT[command]]
    )

    assert result.exit_code == 0, result.output
    assert list(elsewhere.iterdir()) == []  # results go to the project, not here
    if command == "run":
        assert (_run_dir(root) / "summary.csv").exists()


@pytest.mark.parametrize("command", [*NEEDS_A_PROJECT, "catalog"])
def test_a_path_in_no_project_is_refused(tmp_path, command):
    plain = tmp_path / "plain"
    plain.mkdir()

    result = CliRunner().invoke(
        cli, [command, "-p", str(plain), *NEEDS_A_PROJECT.get(command, [])]
    )

    assert result.exit_code == 1
    assert f"{plain} is not in a project" in result.output


#: Flags that are gone: where things are is set once, by `init`, and every Hub
#: model runs from its clone (no `--backend`).
REMOVED = {
    "fetch": ["--config", "--path-to-models", "--path-to-model-repositories"]
    + ["--path-to-envs", "--samplers", "--annotators", "--rebuild"],
    "run": ["--config", "--path-to-models", "--path-to-model-repositories"]
    + ["--path-to-envs", "--samplers", "--annotators"]
    + ["--output-dir", "--backend"],
    "annotate": ["--config", "--path-to-models", "--path-to-model-repositories"]
    + ["--path-to-envs", "--annotators", "--backend"],
    "catalog": ["--config", "--path-to-model-repositories", "--path-to-envs"],
}


@pytest.mark.parametrize(
    "command, flag", [(c, f) for c, flags in REMOVED.items() for f in flags]
)
def test_the_location_flags_are_gone(tmp_path, command, flag):
    result = CliRunner().invoke(cli, [command, flag, str(tmp_path)])

    assert result.exit_code == 2
    assert "No such option" in result.output


# --- the top-level help ---------------------------------------------------------------


def test_every_command_is_described_in_full_in_the_help():
    result = CliRunner().invoke(cli, ["--help"], terminal_width=80)

    assert result.exit_code == 0, result.output
    for name, command in cli.commands.items():
        assert command.short_help, f"{name} has no short description"
        # click cuts a description with "..." when it is too long for the line
        assert command.short_help in " ".join(result.output.split()), name
    # the usage line ends in `[ARGS]...` by design: look only at the command list
    command_list = result.output.split("Commands:")[1].split("Typical use:")[0]
    assert "..." not in command_list


def test_the_help_lists_commands_in_the_order_a_user_needs_them():
    result = CliRunner().invoke(cli, ["--help"], terminal_width=80)

    positions = [
        result.output.index(f"  {name} ")
        for name in ("init", "fetch", "run", "annotate", "catalog", "suggest")
    ]

    assert positions == sorted(positions)


def test_the_help_ends_with_a_typical_use():
    result = CliRunner().invoke(cli, ["--help"], terminal_width=80)

    for step in ("chemsampler init my-run", "chemsampler fetch", "chemsampler run"):
        assert step in result.output
