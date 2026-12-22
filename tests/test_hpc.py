import dataclasses
import json
import os
import signal
import subprocess
import threading
import time
from pathlib import Path

import pandas as pd
import pytest
from click.testing import CliRunner

from chemsampler import config, runs
from chemsampler.cli import cli
from chemsampler.cli.options import resolve_mode
from chemsampler.hpc import executor as executor_module
from chemsampler.hpc.jobs import Job
from chemsampler.hpc.profiles import Profile, default_name, load_profile
from chemsampler.hpc.slurm import (
    DONE,
    FAILED,
    PENDING,
    RUNNING,
    Cluster,
    ClusterImages,
    JobState,
    Unreachable,
    parse_states,
    sbatch_argv,
)

from .conftest import make_image, make_project, write_profiles

# --- fake models that a "node" (bash) can run -----------------------------------------

#: run.sh bodies: the samplers lengthen the molecule they get (CCO: CCON, CCOC and
#: CCOCC); the annotator scores each SMILES by its length, so values are easy to
#: predict.
RUN_SH = {
    "eos9taz": (
        'awk -F, \'NR==1{print "smi_0,smi_1"} NR>1{print $1"N,"$1"C"}\' "$2" > "$3"\n'
    ),
    "eos8nyg": 'awk -F, \'NR==1{print "smi_00"} NR>1{print $1"CC"}\' "$2" > "$3"\n',
    "eos4zfy": (
        'awk -F, \'NR==1{print "smiles,score"} NR>1{print $1","length($1)}\' '
        '"$2" > "$3"\n'
    ),
}
ANNOTATORS = (
    "source,model,version,cutoff,direction,priority\n"
    "ersilia,eos4zfy,v1,1000,higher,primary\n"
    "rdkit,qed,,0-1,range,guard-rail\n"
)
PROFILES = {"test": {"partition": "fake", "nodes": ["node-a", "node-b"]}}


def _fake_models(store_root, run_sh=RUN_SH):
    """Each model's image in `store_root/sif`: the profile's and a local run's."""
    for model, body in run_sh.items():
        make_image(store_root / "sif", model, run_sh="#!/bin/bash\n" + body)


def _run_sh(store_root, model):
    """The run.sh a fake image of `_fake_models` runs."""
    return store_root / "sif" / ".frameworks" / f"{model}_v1" / "run.sh"


@pytest.fixture
def project(tmp_path, store_root, monkeypatch):
    """A project whose three Hub models and RDKit annotator a fake node can run."""
    monkeypatch.setattr(config, "validate_models", lambda **kwargs: None)
    _fake_models(store_root)
    root = tmp_path / "proj"
    make_project(root)
    (root / "input" / "annotators.csv").write_text(ANNOTATORS)
    profiles = {
        "test": {
            **PROFILES["test"],
            "sif": str(store_root / "sif"),
            "work": str(tmp_path / "cluster" / "work"),
        }
    }
    write_profiles(store_root, profiles)
    monkeypatch.setattr(executor_module, "_FAST_CHECK_SECONDS", 0.01)
    monkeypatch.setattr(executor_module, "_SLOW_CHECK_SECONDS", 0.01)
    return root


class FakeCluster(Cluster):
    """
    Stands in for Slurm: a job runs (bash job.sh, as a node would) the first time
    it is checked. `hold(folder)` keeps a job pending instead; `on_check` sees
    every check first. Files are copied to and fro by the real `Cluster` code,
    run here with bash: the profile's `work` plays the cluster's disk.
    """

    def __init__(self):
        super().__init__(Profile("fake"))
        self.argvs, self.folders, self.outcomes = [], {}, {}
        self.cancelled, self.preflights, self.problems = [], [], []
        self.hold = lambda folder: False
        self.queued = set()  # job ids that stay pending until cancelled
        self.listings = 0
        self.on_check = None

    def __call__(self, profile):  # used in place of the Cluster class
        self.profile = dataclasses.replace(profile, ssh=None)
        return self

    def other_nodes(self):
        self.listings += 1
        return ["node-x", "node-y"]

    def submit(self, argvs):
        ids = []
        for argv in argvs:
            job_id = str(1000 + len(self.argvs))
            self.argvs.append(argv)
            self.folders[job_id] = Path(argv[-1]).parent
            ids.append(job_id)
        return ids

    def states(self, ids):
        if self.on_check is not None:
            self.on_check(self, ids)
        found = {}
        for job_id in ids:
            folder = self.folders[job_id]
            if job_id in self.cancelled:  # sacct keeps it, as Slurm does
                found[job_id] = JobState(job_id, "CANCELLED", FAILED)
                continue
            if job_id in self.queued or self.hold(folder):
                found[job_id] = JobState(job_id, "PENDING", PENDING)
                continue
            if job_id not in self.outcomes:
                ran = subprocess.run(
                    ["bash", str(folder / "job.sh")],
                    capture_output=True,
                    text=True,
                    check=False,
                )
                (folder / "slurm.err").write_text(ran.stderr)
                ok = ran.returncode == 0
                self.outcomes[job_id] = JobState(
                    job_id,
                    "COMPLETED" if ok else "FAILED",
                    DONE if ok else FAILED,
                    node="node-a",
                    elapsed=2.0,
                    exit_code=f"{ran.returncode}:0",
                )
            found[job_id] = self.outcomes[job_id]
        return found

    def cancel(self, ids):
        self.cancelled.extend(ids)

    def preflight(self, folders=(), make=()):
        self.preflights.append([str(f) for f in (*folders, *make)])
        for folder in make:
            Path(folder).mkdir(parents=True, exist_ok=True)
        return list(self.problems)


@pytest.fixture
def cluster(monkeypatch):
    fake = FakeCluster()
    monkeypatch.setattr(executor_module, "Cluster", fake)
    return fake


def _run(root, *args):
    """Two rounds: round 2 runs its one new seed (s1, CCOCC) with both samplers."""
    options = ["--n-rounds", "2", "--new-seeds", "1", "--max-pairs", "0", *args]
    return CliRunner().invoke(
        cli, ["run", "-p", str(root), "--seed-smiles", "CCO", *options]
    )


def _same_tables(here, there):
    """Two runs' tables are the same, to the last digit (but for times)."""
    names = sorted(p.name for p in here.glob("*.csv"))
    assert names == sorted(p.name for p in there.glob("*.csv")) == TABLES
    for name in names:
        one, other = (
            pd.read_csv(folder / name, float_precision="round_trip").drop(
                columns="seconds", errors="ignore"
            )
            for folder in (here, there)
        )
        pd.testing.assert_frame_equal(one, other, check_exact=True)


TABLES = [
    "compounds.csv",
    "pairs.csv",
    "round0.csv",
    "round1.csv",
    "round2.csv",
    "seeds.csv",
    "summary.csv",
]


def _runs(root):
    return runs.list_runs(root / "runs")


# --- a whole run on the "cluster" --------------------------------------------------------


def test_a_run_on_the_cluster_gives_the_same_tables_as_a_local_run(project, cluster):
    local = _run(project)
    on_cluster = _run(project, "--hpc", "test")

    assert local.exit_code == 0, local.output
    assert on_cluster.exit_code == 0, on_cluster.output
    here, there = _runs(project)
    _same_tables(here, there)  # RDKit's qed included
    assert json.loads((there / "inputs.json").read_text())["run"]["hpc"] == "test"


def test_each_step_of_a_round_is_one_wave_of_jobs_recorded_in_jobs_json(
    project, cluster
):
    result = _run(project, "--hpc", "test")

    assert result.exit_code == 0, result.output
    [run] = _runs(project)
    record = json.loads((run / "jobs.json").read_text())
    assert record["profile"] == "test"
    waves = {}
    for job in record["jobs"]:
        waves.setdefault(job["stage"], set()).add(job["model"])
        assert job["state"] == "COMPLETED" and job["node"] == "node-a"
        assert (run / job["folder"] / "job.sh").is_file()
    assert waves == {  # qed is scored here, never as a job
        "Round 0 · annotation": {"eos4zfy"},
        "Round 1 · sampling": {"eos9taz", "eos8nyg"},
        "Round 1 · annotation": {"eos4zfy"},
        "Round 2 · sampling": {"eos9taz", "eos8nyg"},
        "Round 2 · annotation": {"eos4zfy"},
    }
    assert "Round 1 · sampling: 2 job(s) done" in result.output
    for argv in cluster.argvs:  # only where the profile allows
        assert "--partition=fake" in argv and "--exclude=node-x,node-y" in argv


def test_a_job_is_one_seed_and_one_model(project, cluster):
    (project / "input" / "seeds.csv").write_text("smiles\nCCO\nCCCO\n")

    result = CliRunner().invoke(
        cli, ["run", "-p", str(project), "--n-rounds", "1", "--hpc", "test"]
    )

    assert result.exit_code == 0, result.output
    [run] = _runs(project)
    jobs = json.loads((run / "jobs.json").read_text())["jobs"]
    by_step = {}
    for job in jobs:
        by_step.setdefault(job["stage"], []).append((job["seed"], job["model"]))
    assert {step: sorted(pairs) for step, pairs in by_step.items()} == {
        "Round 0 · annotation": [("s0", "eos4zfy"), ("s1", "eos4zfy")],
        "Round 1 · sampling": [
            ("s0", "eos8nyg"),
            ("s0", "eos9taz"),
            ("s1", "eos8nyg"),
            ("s1", "eos9taz"),
        ],
        "Round 1 · annotation": [("s0", "eos4zfy"), ("s1", "eos4zfy")],
    }
    for job in jobs:
        assert Path(job["folder"]).name == f"{job['seed']}-{job['model']}"
        if "sampling" in job["stage"]:  # one compound a job
            rows = (run / job["folder"] / "input.csv").read_text().split()
            assert rows == ["smiles", {"s0": "CCO", "s1": "CCCO"}[job["seed"]]]


def test_the_models_of_a_step_wait_on_the_cluster_together(project, cluster):
    # a job is held until its whole step is submitted: run one model at a time and
    # this never happens, the checks run out and the run fails
    checks = []

    def whole_step_submitted(fake, ids):
        checks.append(ids)
        if len(checks) > 2000:
            raise RuntimeError("the step was never submitted as a whole")

    def held(folder):  # a sampling step has two models; an annotation step one
        if "sampling" not in folder.parent.name:
            return False
        siblings = [f for f in cluster.folders.values() if f.parent == folder.parent]
        return len(siblings) < 2

    cluster.on_check, cluster.hold = whole_step_submitted, held

    result = _run(project, "--hpc", "test")

    assert result.exit_code == 0, result.output


def test_annotate_scores_the_seeds_on_the_cluster_and_leaves_nothing(
    project, cluster, monkeypatch, tmp_path
):
    monkeypatch.setattr("tempfile.tempdir", str(tmp_path / "tmp"))
    (tmp_path / "tmp").mkdir()
    (project / "input" / "seeds.csv").write_text("smiles\nCCO\nCCCO\n")
    command = ["annotate", "-p", str(project), "--hpc", "test"]

    result = CliRunner().invoke(cli, command)

    assert result.exit_code == 0, result.output
    assert "eos4zfy" in result.output and "CCCO" in result.output
    [argv] = cluster.argvs  # both seeds in one job; qed is computed here
    assert "--partition=fake" in argv and "--exclude=node-x,node-y" in argv
    assert not list((tmp_path / "tmp").iterdir())
    assert not [p for p in (tmp_path / "cluster").rglob("*") if p.is_file()]


def test_annotate_keeps_the_files_of_a_failed_job(
    project, cluster, store_root, monkeypatch, tmp_path
):
    monkeypatch.setattr("tempfile.tempdir", str(tmp_path / "tmp"))
    (tmp_path / "tmp").mkdir()
    _run_sh(store_root, "eos4zfy").write_text(BOOM)
    command = ["annotate", "-p", str(project), "--hpc", "test", "--smiles", "CCO"]

    result = CliRunner().invoke(cli, command)

    assert result.exit_code == 1
    assert "eos4zfy: Slurm job" in result.output and "boom" in result.output
    [folder] = (tmp_path / "tmp").iterdir()
    assert list(folder.rglob("slurm.err"))


BOOM = '{ echo "boom: out of memory" >&2; exit 1; }\n'


def test_a_failed_annotator_job_stops_the_run_cancels_the_rest_and_keeps_rounds(
    project, cluster, store_root
):
    # round 2 scores what s1 and s2 gave, a job each: s1's fails, s2's waits
    _run_sh(store_root, "eos4zfy").write_text(
        f'grep -q CCCCOCC "$2" && {BOOM}{RUN_SH["eos4zfy"]}'
    )
    cluster.hold = lambda f: "round2" in str(f) and f.name == "s2-eos4zfy"

    result = _run(project, "--hpc", "test", "--new-seeds", "2")

    assert result.exit_code == 1
    assert "eos4zfy on s1: Slurm job" in result.output and "FAILED" in result.output
    assert "slurm.err" in result.output and "boom: out of memory" in result.output
    [held] = [i for i, f in cluster.folders.items() if cluster.hold(f)]
    assert cluster.cancelled == [held]
    assert "Cancelled 1 job(s) still on the cluster." in result.output
    [run] = _runs(project)
    assert pd.read_csv(run / "summary.csv")["round"].tolist() == [0, 1]
    record = json.loads((run / "jobs.json").read_text())
    states = {job["job_id"]: job["state"] for job in record["jobs"]}
    assert states[held] == "CANCELLED"


def test_a_failed_sampler_job_is_skipped_and_the_run_goes_on(
    project, cluster, store_root
):
    _run_sh(store_root, "eos9taz").write_text(BOOM)

    result = _run(project, "--hpc", "test")

    assert result.exit_code == 0, result.output
    output = " ".join(result.output.split())
    assert "Round 1 · sampling: 1 job(s) done, 1 failed" in output
    assert "eos9taz on s0 failed and is skipped" in output
    assert "boom: out of memory" in output
    assert cluster.cancelled == []
    [run] = _runs(project)
    states = pd.read_csv(run / "pairs.csv").groupby("sampler")["state"].unique()
    assert {k: list(v) for k, v in states.items()} == {
        "eos8nyg": ["done"],
        "eos9taz": ["failed"],
    }


def test_a_round_whose_sampler_jobs_all_fail_stops_the_run(
    project, cluster, store_root
):
    for model in ("eos9taz", "eos8nyg"):
        _run_sh(store_root, model).write_text(BOOM)

    result = _run(project, "--hpc", "test")

    assert result.exit_code == 1
    assert "every sampler call of round 1 failed" in result.output
    assert "boom: out of memory" in result.output
    [run] = _runs(project)
    assert json.loads((run / "inputs.json").read_text())["run"]["status"] == "failed"


def test_ctrl_c_cancels_the_jobs_on_the_cluster_and_keeps_finished_rounds(
    project, cluster
):
    cluster.hold = lambda f: "round2" in str(f)
    pressed = []

    def interrupt_in_round_2(fake, ids):
        # a real SIGINT, as a terminal sends: it also wakes a thread that waits
        if not pressed and any(fake.hold(fake.folders[i]) for i in ids):
            pressed.append(True)
            signal.pthread_kill(threading.main_thread().ident, signal.SIGINT)

    cluster.on_check = interrupt_in_round_2

    result = _run(project, "--hpc", "test")

    assert result.exit_code == 0, result.output
    assert "Partial results written" in result.output
    round2 = sorted(i for i, f in cluster.folders.items() if "round2" in str(f))
    assert round2 and sorted(cluster.cancelled) == round2
    [run] = _runs(project)
    assert pd.read_csv(run / "summary.csv")["round"].tolist() == [0, 1]
    record = json.loads((run / "jobs.json").read_text())
    states = {job["job_id"]: job["state"] for job in record["jobs"]}
    assert all(states[i] == "CANCELLED" for i in round2)


def test_ctrl_c_cancels_and_counts_only_the_jobs_slurm_still_runs(
    project, cluster, monkeypatch
):
    pressed, released = [], []
    cluster.hold = lambda f: (
        "round2" in str(f) and not (released and f.name == "s1-eos9taz")
    )

    def interrupt_then_finish_one(fake, ids):
        if pressed:  # the next check: the eos9taz job has finished meanwhile
            released.append(True)
        elif any(fake.hold(fake.folders[i]) for i in ids):
            # the watcher waits long now, so the next check is the one made
            # before cancelling
            monkeypatch.setattr(executor_module, "_FAST_CHECK_SECONDS", 60)
            monkeypatch.setattr(executor_module, "_SLOW_CHECK_SECONDS", 60)
            pressed.append(True)
            signal.pthread_kill(threading.main_thread().ident, signal.SIGINT)

    cluster.on_check = interrupt_then_finish_one

    result = _run(project, "--hpc", "test")

    assert result.exit_code == 0, result.output
    assert "Cancelled 1 job(s) still on the cluster." in result.output
    round2 = {f.name: i for i, f in cluster.folders.items() if "round2" in str(f)}
    assert cluster.cancelled == [round2["s1-eos8nyg"]]
    [run] = _runs(project)
    record = json.loads((run / "jobs.json").read_text())
    states = {job["job_id"]: job["state"] for job in record["jobs"]}
    assert states[round2["s1-eos9taz"]] == "COMPLETED"
    assert states[round2["s1-eos8nyg"]] == "CANCELLED"


def test_ctrl_c_after_every_job_finished_cancels_nothing(project, cluster, monkeypatch):
    pressed, released = [], []
    cluster.hold = lambda f: "round2" in str(f) and not released

    def interrupt_then_finish_all(fake, ids):
        if pressed:  # the check before cancelling: both jobs finished meanwhile
            released.append(True)
        elif any(fake.hold(fake.folders[i]) for i in ids):
            monkeypatch.setattr(executor_module, "_FAST_CHECK_SECONDS", 60)
            monkeypatch.setattr(executor_module, "_SLOW_CHECK_SECONDS", 60)
            pressed.append(True)
            signal.pthread_kill(threading.main_thread().ident, signal.SIGINT)

    cluster.on_check = interrupt_then_finish_all

    result = _run(project, "--hpc", "test")

    assert result.exit_code == 0, result.output
    assert cluster.cancelled == []
    assert "Cancelled" not in result.output and "Asked Slurm" not in result.output


def test_when_slurm_cannot_say_what_still_runs_every_unfinished_job_is_cancelled(
    project, cluster, monkeypatch
):
    cluster.hold = lambda f: "round2" in str(f)
    pressed = []

    def interrupt_then_fail(fake, ids):
        if pressed:
            raise RuntimeError("ssh: connection closed")
        if any(fake.hold(fake.folders[i]) for i in ids):
            monkeypatch.setattr(executor_module, "_FAST_CHECK_SECONDS", 60)
            monkeypatch.setattr(executor_module, "_SLOW_CHECK_SECONDS", 60)
            pressed.append(True)
            signal.pthread_kill(threading.main_thread().ident, signal.SIGINT)

    cluster.on_check = interrupt_then_fail

    result = _run(project, "--hpc", "test")

    assert result.exit_code == 0, result.output
    assert "Asked Slurm to cancel 2 job(s)." in result.output
    round2 = sorted(i for i, f in cluster.folders.items() if "round2" in str(f))
    assert sorted(cluster.cancelled) == round2


def test_checks_that_keep_failing_stop_the_run_after_a_while(
    project, cluster, monkeypatch
):
    monkeypatch.setattr(executor_module, "_CHECK_FAILURES_SECONDS", 0.2)

    def down(fake, ids):
        raise RuntimeError("ssh: connection refused")

    cluster.on_check = down

    result = _run(project, "--hpc", "test")

    assert result.exit_code == 1
    assert "could not check the jobs: ssh: connection refused" in result.output


def _lose_the_cluster(monkeypatch, cluster, during, tries):
    """The cluster goes away at the first call `during` names, for `tries` tries."""
    left = {"tries": tries, "away": False}
    real = {name: getattr(cluster, name) for name in ("call", during)}

    def call(command, data=b""):
        if left["away"] and command == "true":
            left["tries"] -= 1
            left["away"] = left["tries"] > 0
        if left["away"]:
            raise Unreachable("ssh: Network is unreachable")
        return real["call"](command, data)

    def lost(*args):
        if left["tries"] == tries:
            left["away"] = True
        if left["away"]:
            raise Unreachable("ssh: Network is unreachable")
        return real[during](*args)

    monkeypatch.setattr(executor_module, "_TRY_AGAIN_SECONDS", 0.01)
    monkeypatch.setattr(cluster, "call", call)
    monkeypatch.setattr(cluster, during, lost)


@pytest.mark.parametrize("during", ["send", "submit", "states", "receive"])
def test_a_run_waits_for_a_cluster_that_cannot_be_reached(
    project, cluster, monkeypatch, during
):
    _lose_the_cluster(monkeypatch, cluster, during, tries=3)

    result = _run(project, "--hpc", "test")

    assert result.exit_code == 0, result.output
    assert result.output.count("The cluster cannot be reached") == 1
    assert "ssh: Network is unreachable" in result.output
    assert "The cluster answers again" in result.output
    [run] = (project / "runs").iterdir()
    assert sorted(p.name for p in run.glob("*.csv")) == TABLES


def test_a_cluster_that_stays_away_stops_the_run(project, cluster, monkeypatch):
    _lose_the_cluster(monkeypatch, cluster, "states", tries=1_000_000)
    start = time.monotonic()

    result = _run(project, "--hpc", "test", "--max-wait", "0")

    assert result.exit_code == 1
    assert "the cluster could not be reached: ssh: Network" in result.output
    assert "chemsampler resume" in result.output
    assert time.monotonic() - start < 10


def test_ctrl_c_works_while_the_cluster_is_away(project, cluster, monkeypatch):
    _lose_the_cluster(monkeypatch, cluster, "states", tries=1_000_000)
    monkeypatch.setattr(executor_module, "_TRY_AGAIN_SECONDS", 30)
    waiting = cluster.states

    def interrupt(ids):
        threading.Timer(0.3, os.kill, [os.getpid(), signal.SIGINT]).start()
        monkeypatch.setattr(cluster, "states", waiting)
        return waiting(ids)

    monkeypatch.setattr(cluster, "states", interrupt)
    start = time.monotonic()

    result = _run(project, "--hpc", "test")

    assert result.exit_code == 0, result.output
    assert "Interrupted!" in result.output and "chemsampler resume" in result.output
    assert result.output.count("The cluster cannot be reached") == 1
    assert time.monotonic() - start < 10


@pytest.mark.parametrize("code, lost", [(255, True), (1, False)])
def test_only_a_failure_of_ssh_itself_means_unreachable(
    tmp_path, monkeypatch, code, lost
):
    ssh = tmp_path / "ssh"
    ssh.write_text(f"#!/bin/bash\necho no >&2\nexit {code}\n")
    ssh.chmod(0o755)
    monkeypatch.setenv("PATH", f"{tmp_path}{os.pathsep}{os.environ['PATH']}")
    monkeypatch.delenv("SLURM_JOB_ID", raising=False)

    with pytest.raises(RuntimeError, match="on login: no") as failed:
        Cluster(Profile("c", ssh="login")).call("true")

    assert isinstance(failed.value, Unreachable) is lost


def test_progress_updates_in_place_on_a_terminal_and_is_rare_in_a_file(
    monkeypatch, capsys
):
    from chemsampler.utils import progress

    def step():
        line = progress.Progress()
        line.show("1 done")
        line.show("2 done")
        line.end("all done")
        progress.say("Round 1: best 1")
        return capsys.readouterr().out

    assert step() == "all done\nRound 1: best 1\n"
    monkeypatch.setattr(progress, "EVERY_SECONDS", 0)
    assert step() == "1 done\n2 done\nall done\nRound 1: best 1\n"
    monkeypatch.setattr(progress, "live", lambda: True)
    clear = "\r\x1b[K"
    assert step() == f"{clear}1 done{clear}2 done{clear}{clear}Round 1: best 1\n"


def test_jobs_are_checked_often_early_in_a_step_then_less(tmp_path):
    executor = executor_module.SlurmExecutor(
        Profile("t"), tmp_path, there="/w", cluster=FakeCluster()
    )
    assert executor._check_interval() == 10
    executor._began -= 299
    assert executor._check_interval() == 10
    executor._began -= 2
    assert executor._check_interval() == 60


def test_a_job_slurm_does_not_know_counts_as_lost_only_after_ten_minutes(tmp_path):
    executor = executor_module.SlurmExecutor(
        Profile("t"), tmp_path, there="/w", cluster=FakeCluster()
    )
    job = Job(stage="Round 1 · sampling", model_id="eos9taz", folder=tmp_path)
    job.job_id = "1000"
    executor._update([job], {})
    assert executor._failure is None and job.unknown_since is not None
    job.unknown_since -= 599
    executor._update([job], {})
    assert executor._failure is None
    job.unknown_since -= 2
    executor._update([job], {})
    assert "Slurm no longer knows job 1000" in job.failure


def test_a_resumed_cluster_run_cancels_what_a_killed_attempt_left_and_keeps_its_record(
    project, cluster
):
    whole = _run(project, "--hpc", "test")
    assert whole.exit_code == 0, whole.output
    # an attempt stopped in round 2 ...
    cluster.hold = lambda f: "round2" in str(f)
    cluster.on_check = lambda fake, ids: (
        any(fake.hold(fake.folders[i]) for i in ids)
        and signal.pthread_kill(threading.main_thread().ident, signal.SIGINT)
    )
    assert _run(project, "--hpc", "test").exit_code == 0
    _, run = _runs(project)
    round2 = sorted(
        i
        for i, f in cluster.folders.items()
        if "round2" in str(f) and run.name in f.parts
    )
    # ... then killed outright: its round 2 jobs still queued, its lock left
    cluster.cancelled.clear()
    record = json.loads((run / "jobs.json").read_text())
    for job in record["jobs"]:
        if job["job_id"] in round2:
            job["state"] = "PENDING"
    (run / "jobs.json").write_text(json.dumps(record))
    cluster.hold, cluster.on_check = (lambda f: False), None
    cluster.queued = set(round2)

    result = CliRunner().invoke(cli, ["resume", "-p", str(project), run.name])

    assert result.exit_code == 0, result.output
    assert "Cancelled 2 job(s) an earlier attempt left running." in result.output
    assert sorted(cluster.cancelled) == round2
    first, _ = _runs(project)
    _same_tables(first, run)
    jobs = json.loads((run / "jobs.json").read_text())["jobs"]
    assert {job["attempt"] for job in jobs} == {1, 2}
    redone = [job for job in jobs if job["attempt"] == 2]
    assert {job["stage"] for job in redone} == {
        "Round 2 · sampling",
        "Round 2 · annotation",
    }  # rounds 0 and 1 were read back, not sent again
    stale = run / "jobs" / "stopped" / "attempt1" / "04-round2-sampling"
    assert stale.is_dir() and (run / "jobs" / "04-round2-sampling").is_dir()
    assert all(
        job["folder"].startswith("jobs/stopped/attempt1/")
        for job in jobs
        if job["job_id"] in round2
    )


def test_jobs_json_lists_a_job_while_it_waits(project, cluster):
    # a run killed outright (preempted) still leaves the ids of its jobs
    listed = []

    def look(fake, ids):
        path = _runs(project)[0] / "jobs.json"
        record = json.loads(path.read_text()) if path.exists() else {"jobs": []}
        listed.append(set(ids) <= {job["job_id"] for job in record["jobs"]})

    cluster.on_check = look

    assert _run(project, "--hpc", "test").exit_code == 0
    assert listed and all(listed)


def test_problems_found_before_the_run_are_listed_and_nothing_is_sent(project, cluster):
    cluster.problems = ["no node node-b", "no folder /somewhere on the cluster"]

    result = _run(project, "--hpc", "test")

    assert result.exit_code == 1
    assert "cannot run on the cluster of profile 'test'" in result.output
    assert "no node node-b" in result.output
    assert "no folder /somewhere on the cluster" in result.output
    assert cluster.argvs == [] and _runs(project) == []
    [(sif, there)] = cluster.preflights  # the images; the run's folder there
    assert Path(sif).name == "sif"
    assert Path(there).parent == project.parent / "cluster" / "work" / "proj"


def test_the_cluster_folder_is_named_after_the_project_and_the_run(
    project, cluster, tmp_path
):
    # results kept outside the project: the folder above runs/ is not its name
    (project / "chemsampler.json").write_text(
        json.dumps(
            {"path_to_input": "input", "path_to_runs": str(tmp_path / "out" / "runs")}
        )
    )

    result = _run(project, "--hpc", "test", "--n-rounds", "1")

    assert result.exit_code == 0, result.output
    [run_dir] = (tmp_path / "out" / "runs").iterdir()
    [(_, there)] = cluster.preflights
    assert Path(there) == tmp_path / "cluster" / "work" / "proj" / run_dir.name
    names = {
        a.split("=", 1)[1] for argv in cluster.argvs for a in argv if "job-name" in a
    }
    assert "s0-9taz" in names and all(n.startswith("s0-") for n in names)


def test_a_cluster_run_needs_every_image_in_the_profile_s_folder(
    project, cluster, store_root
):
    (store_root / "sif" / "eos8nyg_v1.sif").unlink()

    result = _run(project, "--hpc", "test")

    assert result.exit_code == 1
    assert f"no image in {store_root / 'sif'} for eos8nyg v1" in result.output
    assert "run `chemsampler fetch --hpc test`" in result.output
    assert cluster.argvs == [] and _runs(project) == []


def test_a_cluster_run_needs_the_profile_s_sif(project, cluster, store_root):
    write_profiles(store_root, PROFILES)

    result = _run(project, "--hpc", "test")

    assert result.exit_code == 1 and "profile 'test' has no 'sif'" in result.output
    assert "profile 'test' has no 'work'" in result.output
    assert cluster.argvs == []


def test_a_cluster_run_keeps_everything_here_and_cleans_the_cluster_s_copy(
    project, cluster, store_root
):
    result = _run(project, "--hpc", "test")

    assert result.exit_code == 0, result.output
    [run] = _runs(project)
    here = run / "jobs" / "02-round1-sampling" / "s0-eos9taz"
    for name in ("job.sh", "input.csv", "output.csv", "slurm.err"):
        assert (here / name).is_file(), name
    # the jobs ran from the cluster's copy, which is gone once the run finished
    [there] = [f for f in cluster.folders.values() if f.name == "s0-eos9taz"][:1]
    assert there == (
        project.parent / "cluster" / "work" / "proj" / run.name / here.relative_to(run)
    )
    assert not (project.parent / "cluster" / "work" / "proj" / run.name).exists()


def test_the_nodes_to_keep_off_are_asked_at_each_step(project, cluster, monkeypatch):
    def down_after_the_first():  # Slurm stops answering: the last list still holds
        cluster.listings += 1
        if cluster.listings > 1:
            raise RuntimeError("ssh: connection refused")
        return ["node-x"]

    monkeypatch.setattr(cluster, "other_nodes", down_after_the_first)

    result = _run(project, "--hpc", "test")

    assert result.exit_code == 0, result.output
    # the seed's annotation, then sampling and annotation per round
    assert cluster.listings == 1 + 2 * 2
    for argv in cluster.argvs:
        assert "--exclude=node-x" in argv


def test_no_job_goes_out_without_knowing_the_nodes_to_keep_off(
    project, cluster, monkeypatch
):
    def down():
        raise RuntimeError("ssh: connection refused")

    monkeypatch.setattr(cluster, "other_nodes", down)

    result = _run(project, "--hpc", "test")

    assert result.exit_code == 1
    assert "connection refused" in result.output
    assert cluster.argvs == []


def test_a_job_runs_its_image_from_the_cluster_s_folder(project, cluster, store_root):
    result = _run(project, "--hpc", "test")

    assert result.exit_code == 0, result.output
    [there] = [f for f in cluster.folders.values() if f.name == "s0-eos9taz"][:1]
    [run] = _runs(project)
    job_sh = run / "jobs" / "02-round1-sampling" / "s0-eos9taz" / "job.sh"
    line = job_sh.read_text().splitlines()[-2]  # before the rename
    image = store_root / "sif" / "eos9taz_v1.sif"
    assert f"cd {there}" in job_sh.read_text()
    assert line.startswith(f"singularity exec --cleanenv --bind {there} ")
    assert (
        '--env "PYTHONNOUSERSITE=1,OMP_NUM_THREADS=$threads,MKL_NUM_THREADS=$threads,'
        'OPENBLAS_NUM_THREADS=$threads"' in line
    )
    assert f" {image} bash " in line and line.endswith("/output.partial.csv")
    saved = json.loads((_runs(project)[0] / "inputs.json").read_text())
    assert saved["images"]["eos9taz"]["tag"] == "v1.0.0"


def test_rdkit_annotators_are_not_cluster_jobs(project, cluster, store_root):
    result = _run(project, "--hpc", "test")

    assert result.exit_code == 0, result.output
    assert not [a for a in cluster.argvs if Path(a[-1]).parent.name == "qed"]


def test_a_tanimoto_annotator_is_scored_here_with_local_values(
    project, cluster, store_root
):
    (project / "input" / "annotators.csv").write_text(
        "source,model,version,cutoff,direction,priority\n"
        "ersilia,eos4zfy,v1,1000,higher,primary\n"
        "rdkit,tanimoto,,0-1,range,guard-rail\n"
    )

    local = _run(project, "--local")
    result = _run(project, "--hpc", "test")

    assert local.exit_code == 0 and result.exit_code == 0, result.output
    folders = [Path(argv[-1]).parent for argv in cluster.argvs]
    assert folders and not [f for f in folders if "tanimoto" in f.name]
    here, there = _runs(project)
    for name in ("round1.csv", "round2.csv"):
        pd.testing.assert_frame_equal(
            pd.read_csv(here / name, float_precision="round_trip"),
            pd.read_csv(there / name, float_precision="round_trip"),
            check_exact=True,
        )


def test_an_unknown_profile_says_which_ones_exist(project, cluster):
    result = _run(project, "--hpc", "nope")

    assert result.exit_code == 1
    assert "has no profile 'nope'; it has: test" in result.output


def test_fetch_on_the_cluster_downloads_each_image_as_a_job(
    project, cluster, store_root, tmp_path, monkeypatch
):
    from chemsampler.hub import sif

    there = tmp_path / "cluster-sif"
    work = tmp_path / "cluster" / "work"
    profiles = {"test": {**PROFILES["test"], "sif": str(there), "work": str(work)}}
    write_profiles(store_root, profiles)
    monkeypatch.setattr(sif, "remote", lambda name: sif.Remote(etag="e1", size=3))

    def script(model_id, name, folder, size):  # a "download" a fake node can run
        return (
            f"printf abc > {folder}/{name}\n"
            "printf 'sha256,size,docker,framework,consistency\\n"
            f"s,3,ersiliaos/{model_id}:v1.2.0,/opt/{model_id},Variable\\n'"
            " > output.partial.csv\n"
        )

    monkeypatch.setattr(sif, "download_script", script)
    fetch = ["fetch", "-p", str(project), "eos9taz@v1", "-f"]

    first = CliRunner().invoke(cli, fetch)
    again = CliRunner().invoke(cli, fetch)

    assert first.exit_code == 0, first.output
    assert "eos9taz v1: downloaded (v1.2.0)" in first.output
    assert len(cluster.argvs) == 1  # one job per image; none the second time
    record = json.loads((there / "eos9taz_v1.sif.json").read_text())
    assert record["etag"] == "e1" and record["framework"] == "/opt/eos9taz"
    assert again.exit_code == 0 and "eos9taz v1: present (v1.2.0)" in again.output
    # the job's folder is kept here; its copy on the cluster is gone
    [kept] = list((store_root / "fetch").iterdir())
    assert (kept / "jobs" / "01-fetch" / "eos9taz" / "output.csv").is_file()
    assert list((work / ".fetch").iterdir()) == []


def test_fetch_on_the_cluster_needs_a_sif_folder(project, cluster, store_root):
    write_profiles(store_root, PROFILES)  # no sif

    result = CliRunner().invoke(cli, ["fetch", "-p", str(project), "eos9taz@v1", "-f"])

    assert result.exit_code == 1
    assert "profile 'test' has no 'sif'" in result.output and cluster.argvs == []


# --- profiles ----------------------------------------------------------------------------


_write_profiles = write_profiles


def test_a_profile_gives_each_model_its_own_resources(store_root):
    _write_profiles(
        store_root,
        {
            "c": {
                "ssh": "login",
                "cpus": 4,
                "mem": "8G",
                "time": "01:00:00",
                "models": {"eos8nyg": {"mem": "16G"}},
            }
        },
    )

    profile = load_profile("c")

    assert profile.ssh == "login"
    assert profile.resources("eos8nyg") == {"cpus": 4, "mem": "16G", "time": "01:00:00"}
    assert profile.resources("qed") == {"cpus": 4, "mem": "8G", "time": "01:00:00"}


def test_without_a_profiles_file_it_says_where_to_write_one(store_root):
    with pytest.raises(ValueError, match=f"no {store_root / 'config.json'}"):
        load_profile("c")
    with pytest.raises(ValueError, match="or pass --local"):
        resolve_mode(None, local=False)


@pytest.mark.parametrize(
    "profiles, expected",
    [
        ({"only": {}}, "only"),
        ({"default": "b", "a": {}, "b": {}}, "b"),
    ],
)
def test_the_default_profile_is_named_or_the_only_one(store_root, profiles, expected):
    _write_profiles(store_root, profiles)

    assert default_name() == expected
    assert resolve_mode(None, local=False) == expected
    assert resolve_mode("other", local=False) == "other"
    assert resolve_mode(None, local=True) is None


@pytest.mark.parametrize(
    "profiles, message",
    [
        ({"a": {}, "b": {}}, "no 'default'"),
        ({"default": "c", "a": {}}, "names 'c', not a profile"),
        ({"default": 3, "a": {}}, "must name a profile"),
    ],
)
def test_an_unclear_default_is_explained(store_root, profiles, message):
    _write_profiles(store_root, profiles)

    with pytest.raises(ValueError, match=message):
        default_name()


def test_hpc_and_local_together_are_refused():
    with pytest.raises(ValueError, match="not both"):
        resolve_mode("a", local=True)


def test_a_profile_names_its_folders_on_the_cluster(store_root):
    _write_profiles(
        store_root,
        {"c": {"sif": "/data/sif/", "work": "/scratch/me/cs", "account": "lab"}},
    )

    profile = load_profile("c")
    assert (profile.sif, profile.work, profile.account) == (
        "/data/sif",
        "/scratch/me/cs",
        "lab",
    )


@pytest.mark.parametrize("key", ["mount", "env", "driver"])
def test_a_profile_of_chemsampler_0_1_is_explained(store_root, key):
    _write_profiles(store_root, {"c": {key: {}}})

    with pytest.raises(ValueError, match=f"remove '{key}' "):
        load_profile("c")


@pytest.mark.parametrize(
    "profile, message",
    [
        ({"partitions": "x"}, r"unknown key\(s\) \['partitions'\]"),
        ({"nodes": "node-a"}, "'nodes' must be a list of node names"),
        ({"cpus": 0}, "'cpus' must be a whole number"),
        ({"mem": 8}, "'mem' must be text"),
        ({"poll_seconds": 10}, r"unknown key\(s\) \['poll_seconds'\]"),
        ({"models": {"eos8nyg": {"gpus": 1}}}, r"models.eos8nyg: unknown key"),
        ({"account": 3}, "'account' must be text"),
        ({"sif": "~/sif"}, "'sif' must be an absolute path on the cluster"),
        ({"work": "work"}, "'work' must be an absolute path on the cluster"),
    ],
)
def test_a_malformed_profile_is_explained(store_root, profile, message):
    _write_profiles(store_root, {"c": profile})

    with pytest.raises(ValueError, match=message):
        load_profile("c")


# --- what is sent to Slurm, and what is read back -----------------------------------------


def test_sbatch_asks_for_the_profile_s_nodes_and_the_model_s_resources():
    profile = Profile(
        "c",
        account="lab",
        partition="spot",
        qos="low",
        nodes=("node-a", "node-b"),
        cpus=2,
        mem="4G",
        models={"eos8nyg": {"cpus": 8, "time": "02:00:00"}},
    )

    argv = sbatch_argv(
        profile, "eos8nyg", "eos8nyg-r1", "/runs/x", ["node-c", "node-d"]
    )

    assert argv[:2] == ["sbatch", "--parsable"] and argv[-1] == "/runs/x/job.sh"
    for expected in [
        "--job-name=eos8nyg-r1",
        "--nodes=1",
        "--ntasks=1",
        "--cpus-per-task=8",
        "--requeue",
        "--partition=spot",
        "--qos=low",
        "--account=lab",
        "--exclude=node-c,node-d",
        "--mem=4G",
        "--time=02:00:00",
        "--output=/runs/x/slurm.out",
        "--error=/runs/x/slurm.err",
    ]:
        assert expected in argv
    plain = sbatch_argv(Profile("p"), "qed", "qed-r1", "/runs/y")
    flags = [a.split("=")[0] for a in plain]
    assert not {"--exclude", "--partition", "--account"} & set(flags)
    assert not any(a.startswith("--nodelist") for a in argv + plain)


def test_a_profile_s_jobs_keep_off_every_other_node_of_its_partition(monkeypatch):
    asked = []

    def answer(self, script):  # a node per line, again for each partition it is in
        asked.append(script.strip())
        return "node-c\nnode-a\nnode-b\nnode-c\nnode-d\n"

    monkeypatch.setattr(Cluster, "shell", answer)

    def others(*nodes, partition="spot"):
        return Cluster(Profile("c", partition=partition, nodes=nodes)).other_nodes()

    assert others("node-a", "node-b") == ["node-c", "node-d"]
    assert asked == ["sinfo -h -N -p spot -o %N"]
    assert others("node-a", "gone", partition=None) == ["node-b", "node-c", "node-d"]
    assert others() == [] and len(asked) == 2  # no nodes named: any will do
    with pytest.raises(RuntimeError, match="none of the nodes gone in partition spot"):
        others("gone")


def test_files_go_to_the_cluster_and_back_as_tar_over_one_call(tmp_path):
    cluster = Cluster(Profile("here"))  # no ssh: the same commands, run here
    job = tmp_path / "job"
    job.mkdir()
    (job / "job.sh").write_text("echo hi\n")
    (job / "input.csv").write_text("smiles\nCCO\n")
    there = str(tmp_path / "cluster" / "w" / "job")
    (tmp_path / "cluster" / "w" / "job").mkdir(parents=True)
    (tmp_path / "cluster" / "w" / "job" / "stale.csv").write_text("old")

    cluster.send(job, there)
    (Path(there) / "output.csv").write_text("smi_0\nCCN\n")
    back = tmp_path / "back"
    back.mkdir()
    got = cluster.receive(there, back, ("output.csv", "slurm.err"))

    assert sorted(p.name for p in Path(there).iterdir()) == [
        "input.csv",
        "job.sh",
        "output.csv",
    ]  # the folder is made anew
    assert got == ["output.csv"] and (back / "output.csv").read_text() == "smi_0\nCCN\n"
    assert cluster.receive(str(tmp_path / "nowhere"), back, ("output.csv",)) == []
    cluster.write(str(tmp_path / "cluster" / "deep" / "a.json"), "{}\n")
    assert (tmp_path / "cluster" / "deep" / "a.json").read_text() == "{}\n"
    cluster.remove(there)
    assert not Path(there).exists()


def test_an_image_on_the_cluster_counts_only_with_its_record(tmp_path):
    folder = tmp_path / "sif"
    folder.mkdir()
    (folder / "eos1aaa_v1.sif").write_text("image")
    (folder / "eos1aaa_v1.sif.json").write_text('{"tag": "v1.0.0"}')
    (folder / "eos2bbb_v1.sif").write_text("image")  # no record: half fetched
    (folder / "eos3ccc_v1.sif.json").write_text('{"tag": "v1.0.0"}')  # no image
    images = ClusterImages(Cluster(Profile("here")), str(folder))

    names = ["eos1aaa_v1.sif", "eos2bbb_v1.sif", "eos3ccc_v1.sif"]
    assert images.records(names) == {"eos1aaa_v1.sif": {"tag": "v1.0.0"}}
    images.save("eos2bbb_v1.sif", {"tag": "v1.1.0"})
    assert images.records(names)["eos2bbb_v1.sif"] == {"tag": "v1.1.0"}


def test_slurm_states_are_read_from_squeue_then_sacct():
    text = (
        "11|PD|\n"
        "12|R|node-a\n"
        "--\n"
        "11|PENDING|None assigned|0|0:0|2026-11-01T10:00:00|Unknown|Unknown\n"
        "12|RUNNING|node-a|30|0:0|2026-11-01T10:00:00|2026-11-01T10:01:00|Unknown\n"
        "13|COMPLETED|node-b|95|0:0|2026-11-01T10:00:00|2026-11-01T10:01:00|"
        "2026-11-01T10:02:35\n"
        "13.batch|COMPLETED|node-b|95|0:0|x|x|x\n"
        "14|OUT_OF_MEMORY|node-a|12|0:125|x|x|x\n"
        "15|CANCELLED by 1234|node-a|5|0:0|x|x|x\n"
        "16|PREEMPTED|node-a|5|0:0|x|x|x\n"  # left the queue: it is not coming back
    )

    states = parse_states(text)

    assert {i: s.category for i, s in states.items()} == {
        "11": PENDING,
        "12": RUNNING,
        "13": DONE,
        "14": FAILED,
        "15": FAILED,
        "16": FAILED,
    }
    assert states["11"].node == "" and states["13"].elapsed == 95.0
    assert (
        states["13"].ended == "2026-11-01T10:02:35"
        and states["15"].state == "CANCELLED"
    )


def test_a_requeued_job_back_in_the_queue_counts_as_pending():
    states = parse_states("17|PD|\n--\n17|PREEMPTED|node-a|40|0:0|x|x|x\n")

    assert states["17"].category == PENDING


def test_commands_go_over_ssh_when_the_profile_names_a_host(monkeypatch):
    calls = []

    def run(argv, **kwargs):
        calls.append((argv, kwargs["input"].decode()))
        return subprocess.CompletedProcess(argv, 0, b"4242;cluster\n", b"")

    monkeypatch.setattr("chemsampler.hpc.slurm.subprocess.run", run)

    ids = Cluster(Profile("c", ssh="login")).submit([["sbatch", "--parsable", "j.sh"]])
    Cluster(Profile("here")).cancel(["4242"])

    assert ids == ["4242"]
    (over_ssh, script), (here, cancel) = calls
    assert over_ssh[0] == "ssh" and "BatchMode=yes" in over_ssh
    assert over_ssh[-2:] == ["login", "bash -s"] and "sbatch --parsable j.sh" in script
    assert here == ["bash", "-c", "bash -s"] and cancel.strip() == "scancel 4242"


def test_the_checks_look_at_everything_a_job_needs(monkeypatch):
    scripts = []

    def run(argv, **kwargs):
        scripts.append(kwargs["input"].decode())
        return subprocess.CompletedProcess(argv, 0, b"no node node-a\n", b"")

    monkeypatch.setattr("chemsampler.hpc.slurm.subprocess.run", run)
    cluster = Cluster(Profile("c", account="lab", partition="spot", nodes=("node-a",)))

    problems = cluster.preflight(folders=["/sif"], make=["/work/p/run"])

    [script] = scripts
    assert problems == ["no node node-a"]
    assert "singularity" in script and "account=lab" in script
    assert "-p spot" in script and "-n node-a" in script
    assert "[ -d /sif ]" in script and "mkdir -p /work/p/run" in script


def test_inside_a_cluster_job_slurm_is_never_reached_over_ssh(monkeypatch):
    # chemsampler started inside a job uses the same profile as on the login node
    calls = []

    def run(argv, **kwargs):
        calls.append(argv)
        return subprocess.CompletedProcess(argv, 0, b"", b"")

    monkeypatch.setattr("chemsampler.hpc.slurm.subprocess.run", run)
    monkeypatch.setenv("SLURM_JOB_ID", "77")

    Cluster(Profile("c", ssh="login")).cancel(["4242"])

    assert calls == [["bash", "-c", "bash -s"]]


def test_a_job_that_stops_halfway_leaves_no_output(tmp_path):
    from chemsampler.hpc.jobs import write_model_job
    from chemsampler.hub.client import HubModel

    _fake_models(tmp_path, {"eos9taz": 'echo smi_0 > "$3"\nexit 1\n'})
    model = HubModel("eos9taz", "v1")
    job = Job("Round 1 · sampling", "eos9taz", tmp_path / "job")
    sif = tmp_path / "sif"
    _, record = model.image(sif)
    write_model_job(job, model, ["CCO"], record, str(sif), str(job.folder))

    ran = subprocess.run(["bash", str(job.folder / "job.sh")], check=False)

    # a preempted or failed attempt never leaves a file that looks finished
    assert ran.returncode != 0 and not (job.folder / "output.csv").exists()


# --- a completed job's output on a network disk --------------------------------------------


def _waiting(tmp_path, monkeypatch):
    monkeypatch.setattr(executor_module, "_OUTPUT_RETRY_SECONDS", 0.05)
    here, there = tmp_path / "here", tmp_path / "there"
    (here / "job").mkdir(parents=True)
    (there / "job").mkdir(parents=True)
    executor = executor_module.SlurmExecutor(
        Profile("c"), here, there=str(there), cluster=FakeCluster()(Profile("c"))
    )
    return executor, Job("Round 1 · sampling", "eos9taz", here / "job", job_id="1")


def test_an_output_that_shows_late_is_waited_for(tmp_path, monkeypatch):
    executor, job = _waiting(tmp_path, monkeypatch)
    output = tmp_path / "there" / "job" / "output.csv"
    late = threading.Timer(0.3, output.write_text, ["smi_0\nCCN\n"])
    late.start()

    executor._collect(job)

    assert (job.folder / "output.csv").read_text() == "smi_0\nCCN\n"


def test_an_output_that_never_shows_is_an_error(tmp_path, monkeypatch):
    monkeypatch.setattr(executor_module, "OUTPUT_GRACE_SECONDS", 0.2)
    executor, job = _waiting(tmp_path, monkeypatch)
    start = time.monotonic()

    with pytest.raises(RuntimeError, match="completed but its output never appeared"):
        executor._collect(job)

    assert time.monotonic() - start < 5
