"""A run's folder: what the run started with, how far it got, and who runs it.

`chemsampler run` makes the folder before the first round, with a copy of the
inputs and an `inputs.json` of the options. Every round's table, of all the seeds,
is saved there as soon as it is made (see `search`'s `checkpoint`), so a run
stopped in any way, even killed, continues with `chemsampler resume` from what is
there.
"""

import csv
import dataclasses
import json
import os
import shutil
import socket
from dataclasses import dataclass
from pathlib import Path

from .settings import Settings
from .utils.jsonfile import read_object

RECORD_FILE = "inputs.json"

#: The inputs as the run found them; `resume` reads these, not the project's,
#: which may have changed since.
INPUT_FOLDER = "input"
INPUT_FILES = ("seeds.csv", "samplers.csv", "annotators.csv")

#: Who is running the run right now: host, process and Slurm job.
LOCK_FILE = "run.lock"

#: How many runs a message lists at most.
_LISTED = 10


def start(run_dir, input_dir, record: dict) -> None:
    """Make a new run's folder: a copy of its inputs, and its record."""
    copy = Path(run_dir) / INPUT_FOLDER
    copy.mkdir(parents=True)
    for name in INPUT_FILES:
        if (Path(input_dir) / name).is_file():
            shutil.copy(Path(input_dir) / name, copy / name)
    write_record(run_dir, record)


def read_record(run_dir) -> dict:
    """The run's `inputs.json`: its models and options, and its `status`."""
    return read_object(Path(run_dir) / RECORD_FILE)


def write_record(run_dir, record: dict) -> None:
    path = Path(run_dir) / RECORD_FILE
    path.with_suffix(".partial").write_text(json.dumps(record, indent=2) + "\n")
    os.replace(path.with_suffix(".partial"), path)


def set_status(run_dir, record: dict, status: str) -> None:
    """Record how the run stands: running, finished, stopped or failed."""
    record["run"]["status"] = status
    write_record(run_dir, record)


@dataclass(frozen=True)
class Progress:
    """
    How far a run got.

    Parameters
    ----------
    rounds : int
        The rounds it finished, round 0 (the inputs) not counted.
    stale : int
        The most of them in a row that brought no improvement.
    best : float or None
        The best score so far, that of the best input included.
    """

    rounds: int
    stale: int
    best: float | None


def progress(run_dir) -> Progress:
    """Read how far a run got from its tables."""
    folder, rounds = Path(run_dir), 0
    while (folder / f"round{rounds + 1}.csv").is_file():
        rounds += 1
    longest, streak, best = 0, 0, None
    if (folder / "summary.csv").is_file():
        with open(folder / "summary.csv", newline="") as f:
            for row in csv.DictReader(f):
                if int(row["round"]) > rounds:  # its table was never saved
                    break
                if row["is_new_best"] == "True":
                    best, streak = float(row["score"]), 0
                elif row["round"] != "0":
                    streak += 1
                    longest = max(longest, streak)
    return Progress(rounds, longest, best)


def why_too_old(run_dir, record: dict) -> str | None:
    """Why this chemsampler cannot continue a run an older one made, or None."""
    run_dir, run = Path(run_dir), record.get("run", {})
    if not (run_dir / INPUT_FOLDER).is_dir() or "status" not in run:
        return (
            f"{run_dir} was made before chemsampler could resume runs: it has no "
            "copy of its inputs"
        )
    names = [field.name for field in dataclasses.fields(Settings)]
    if any(run.get(k) is not None for k in ("tanimoto_cutoff", "original_seed_smiles")):
        why = (
            "with --tanimoto-cutoff or --original-seed-smiles, which runs no longer "
            "take (a Tanimoto limit is now an annotator, rdkit,tanimoto)"
        )
    elif "mode" in run:
        why = "before runs had one primary annotator and new output columns"
    elif not isinstance(run.get("seeds"), dict):
        why = "before all seeds shared each round"
    elif "path_to_envs" in record:
        why = "whose models ran from clones and conda environments"
    elif any(name not in run for name in names):
        why = "before runs rated seed-sampler pairs"
    elif "max_seed_tanimoto" in run:
        why = "before tanimoto compared compounds with all the seeds so far"
    elif "samplers" not in record:
        why = "before generators and similarity models were one list of samplers"
    else:
        return None
    return f"{run_dir.name} was made by an older chemsampler, {why}: start it again"


def describe(run_dir) -> str:
    """A run in one line: its id, how it stands, its rounds and its best score."""
    try:
        record = read_record(run_dir)
        run = record.get("run", {})
        name, status = run.get("id") or Path(run_dir).name, run.get("status")
        if why_too_old(run_dir, record):
            return f"{name}  {status or 'unknown'}, made by an older chemsampler"
        if status == "running":  # as a killed run still says
            try:
                check_lock(run_dir)
                status = "stopped"
            except ValueError:
                pass
        so_far = progress(run_dir)
    except (ValueError, KeyError, OSError):
        return f"{Path(run_dir).name}  cannot be read"
    line = f"{name}  {status}, {so_far.rounds} of {run['n_rounds']} rounds"
    return line if so_far.best is None else f"{line}, best {so_far.best:.4g}"


def list_runs(runs_dir) -> list[Path]:
    """
    The runs in `runs_dir`, oldest first: by the time in their names, then, for
    runs started in the same second, by when their copy of the inputs was made.
    """
    folder = Path(runs_dir)
    if not folder.is_dir():
        return []

    def started(path: Path):
        copy = path / INPUT_FOLDER
        return path.name[:19], copy.stat().st_mtime_ns if copy.exists() else 0

    found = [p for p in folder.iterdir() if (p / RECORD_FILE).is_file()]
    return sorted(found, key=started)


def find_run(runs_dir, name: str | None = None) -> Path:
    """
    A run's folder: `name` as a path, as a folder of `runs_dir` or as a run's id
    (`a3f9c2`, the end of its folder's name), or the latest run.

    Raises
    ------
    ValueError
        If there is no such run (or no run at all).
    """
    folder = Path(runs_dir)
    if name is None:
        runs = list_runs(folder)
        if not runs:
            raise ValueError(f"no runs in {folder} yet")
        return runs[-1]
    for path in (Path(name), folder / name):
        if (path / RECORD_FILE).is_file():
            return Path(os.path.abspath(path))
    if folder.is_dir() and name and "/" not in name:
        found = sorted(
            p
            for p in folder.iterdir()
            if p.name.endswith(f"_{name}") and (p / RECORD_FILE).is_file()
        )
        if len(found) == 1:
            return Path(os.path.abspath(found[0]))
        if found:
            raise ValueError(
                f"{name} is the id of several runs: " + ", ".join(p.name for p in found)
            )
    runs = list_runs(folder)[::-1]
    if not runs:
        raise ValueError(f"{name} is not a run: there are none in {folder} yet")
    raise ValueError(
        f"{name} is not a run: nothing in {folder} has that name or id. "
        + ("Its runs" if len(runs) <= _LISTED else f"Its last {_LISTED} runs")
        + ", latest first:"
        + "".join(f"\n  {describe(path)}" for path in runs[:_LISTED])
    )


def take_lock(run_dir, job_alive=None) -> None:
    """
    Mark the run as being run here, unless it may still be running elsewhere.

    Parameters
    ----------
    run_dir : str or Path
        The run's folder.
    job_alive : callable, optional
        Whether a Slurm job id is still pending or running; without it, a run
        held by a job is taken to be possibly alive.

    Raises
    ------
    ValueError
        If the lock names a live job (other than this one), a live process on
        this machine, or a process on another machine.
    """
    path = Path(run_dir) / LOCK_FILE
    here = _whoami()
    if path.exists():
        check_lock(run_dir, job_alive)
    path.write_text(json.dumps(here) + "\n")


def check_lock(run_dir, job_alive=None) -> None:
    """Raise ValueError if the run may be going elsewhere (see `take_lock`)."""
    path = Path(run_dir) / LOCK_FILE
    try:
        held = json.loads(path.read_text())
    except FileNotFoundError:
        return
    except (OSError, ValueError):
        held = {}
    here = _whoami()
    job, host, pid = held.get("job"), held.get("host"), held.get("pid")
    if job:
        if job == here["job"]:
            return  # a requeued job, taking its own run back
        if job_alive is None:
            raise ValueError(
                f"the run may still be going as Slurm job {job}; if it is not, "
                f"delete {path}"
            )
        if job_alive(job):
            raise ValueError(
                f"the run is still going as Slurm job {job}; stop it with "
                f"`scancel {job}` first"
            )
        return
    if host == here["host"]:
        if _alive(pid):
            raise ValueError(
                f"the run is still going on this machine (process {pid}); stop it "
                f"first, or delete {path} if that process is not chemsampler"
            )
        return
    raise ValueError(
        f"the run may still be going on {host} (process {pid}); if it is not, "
        f"delete {path}"
    )


def release_lock(run_dir) -> None:
    (Path(run_dir) / LOCK_FILE).unlink(missing_ok=True)


def _whoami() -> dict:
    return {
        "host": socket.gethostname(),
        "pid": os.getpid(),
        "job": os.environ.get("SLURM_JOB_ID"),
    }


def _alive(pid) -> bool:
    if not isinstance(pid, int):
        return False
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:  # someone else's process
        return True
    return True
