"""Running a round's models as Slurm jobs, side by side (`run --hpc NAME`).

The run, its folder and every job's files stay on this machine. A job's folder
is copied to the cluster (the profile's `work`), run there, and its output and
logs copied back: this machine only talks to the cluster over ssh.
"""

import json
import os
import posixpath
import re
import shutil
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
from pathlib import Path

import pandas as pd

from ..execution import Ran, seed_id
from ..hub.client import ModelFailed, read_output
from ..utils import progress
from .jobs import Job, stage_folder, write_model_job, write_script_job
from .profiles import Profile, load_profile
from .slurm import (
    DONE,
    FAILED,
    PENDING,
    RUNNING,
    Cluster,
    ClusterImages,
    Unreachable,
    sbatch_argv,
)

#: How long a job's output may take to show on the cluster's disk once Slurm
#: says the job completed (network filesystems cache what a folder holds), and
#: how often it is looked for meanwhile.
OUTPUT_GRACE_SECONDS = 60
_OUTPUT_RETRY_SECONDS = 5

#: What is copied back from a job's folder on the cluster.
_RESULTS = ("output.csv", "slurm.out", "slurm.err")

#: Jobs are checked every `_FAST_CHECK_SECONDS` for the first `_FAST_FOR_SECONDS`
#: of a step (most jobs take seconds), then every `_SLOW_CHECK_SECONDS`.
_FAST_CHECK_SECONDS = 10
_FAST_FOR_SECONDS = 300
_SLOW_CHECK_SECONDS = 60

#: How long Slurm may not know a submitted job before it counts as lost.
_UNKNOWN_SECONDS = 600

#: How long checks may fail in a row (Slurm not answering) before the run stops.
_CHECK_FAILURES_SECONDS = 180

#: Minutes to wait for a cluster that cannot be reached (VPN or ssh down) before
#: the run stops (`run --max-wait`), and how often it is tried meanwhile.
MAX_WAIT_MINUTES = 60
_TRY_AGAIN_SECONDS = 20

RECORD_FILE = "jobs.json"


def _stage_number(label: str) -> int | None:
    """A step's place in the run, from its label alone: the same on every attempt.

    Round r's sampling is 2r and its annotation 2r + 1 (the seeds' is 1).
    """
    found = re.fullmatch(r"Round (\d+) · (sampling|annotation)", label)
    if found is None:
        return None
    return 2 * int(found.group(1)) + (found.group(2) == "annotation")


class SlurmExecutor:
    """
    Send every model call to a Slurm cluster as a job (see `chemsampler.execution`).

    Calls made side by side through `map` become parallel jobs, one per seed and
    model, and each waits for its own. All of them are checked together, every
    10 s in a step's first 5 min and every 60 s after, and a line says how many
    are waiting, running and done. While the cluster cannot be reached, everything
    waits for it, for up to `max_wait` minutes: its jobs go on meanwhile. Leaving the `with` block on any exception, Ctrl-C included, cancels
    every job still on the cluster. `jobs.json` in the run folder records every
    job.

    Parameters
    ----------
    profile : Profile
        The cluster profile.
    run_dir : str or Path
        The run's folder: the jobs' folders go in its `jobs/`, beside `jobs.json`.
    there : str
        The same folder on the cluster, in the profile's `work`: the jobs'
        folders are copied there and run from there.
    cluster : Cluster, optional
        What submits and checks the jobs (by default, the profile's).
    say : callable, optional
        Where messages go.
    """

    def __init__(
        self,
        profile: Profile,
        run_dir,
        *,
        there: str,
        cluster=None,
        say=progress.say,
    ):
        self.profile = profile
        self.run_dir = Path(run_dir)
        self.there = there
        self.cluster = cluster or Cluster(profile)
        #: Each Hub model's image record, by model id (see `prepare`).
        self.images: dict[str, dict] = {}
        #: The nodes this step's jobs keep off (see `stage`); None: not known yet.
        self._exclude: list[str] | None = None
        self.say = say
        self.max_wait: float = MAX_WAIT_MINUTES
        self._lock = threading.Condition()
        self._jobs: list[Job] = []
        self._label, self._number, self._began = "jobs", 0, time.monotonic()
        self._progress = progress.Progress()
        #: Held by the one thread that tries an unreachable cluster again.
        self._trying = threading.Lock()
        self._answered = time.monotonic()  # when an unreachable cluster came back
        self._failure = None
        self._stop = threading.Event()
        self._watcher = None
        #: What earlier attempts at this run (stopped, then resumed) left in jobs.json.
        self._earlier: list[dict] = []
        self._attempt = 1

    # --- the executor interface (chemsampler.execution) --------------------------

    def map(self, function, items) -> list:
        """`function` applied to each item in its own thread, results in order."""
        items = list(items)
        if len(items) < 2:
            return [function(item) for item in items]
        with ThreadPoolExecutor(max_workers=len(items)) as pool:
            futures = [pool.submit(function, item) for item in items]
            try:
                return [future.result() for future in futures]
            except BaseException:
                self._halt()  # the others stop waiting, so the pool can close
                raise

    def run_model(self, model, smiles_list: list[str]) -> Ran:
        """Run a Hub model as one job and read its output as a local run would."""
        record = self.images.get(model.model_id)
        if record is None:
            raise RuntimeError(f"{model.model_id}: no image was checked for it")
        job = self._new_job(model.model_id)
        there = self._there(job.folder)
        write_model_job(job, model, smiles_list, record, self.profile.sif, there)
        self._run(job)
        table = read_output(job.folder / "output.csv", job.what)
        return Ran(table, job.state.elapsed or 0.0)

    def run_script(self, name: str, body: str) -> pd.DataFrame:
        """Run a shell script of chemsampler's own as one job; its `output.csv`."""
        job = self._new_job(name)
        write_script_job(job, body, self._there(job.folder))
        self._run(job)
        return pd.read_csv(job.folder / "output.csv", dtype=str, keep_default_na=False)

    @contextmanager
    def stage(self, label: str):
        """Name a step of a round; its jobs share a folder and a progress line."""
        with self._lock:
            number = _stage_number(label)
            self._number = self._number + 1 if number is None else number
            self._label, self._began = label, time.monotonic()
            self._progress = progress.Progress()
            self._set_aside(stage_folder(self.run_dir, self._number, label))
        self._exclude = self._other_nodes()
        yield
        jobs = self._stage_jobs()
        if jobs:
            failed = sum(job.failure is not None for job in jobs)
            but = f", {failed} failed" if failed else ""
            self._progress.end(
                f"{label}: {len(jobs) - failed} job(s) done{but} ({self._minutes()})"
            )
        self._write_record()

    # --- the run's lifetime ---------------------------------------------------------

    def clean_up(self) -> None:
        """Delete this folder's copy on the cluster (the run is over)."""
        try:
            self.cluster.remove(self.there)
        except RuntimeError as e:
            self.say(f"Could not delete {self.there} on the cluster: {e}")

    def __enter__(self):
        self._take_over()
        return self

    def job_alive(self, job_id: str) -> bool:
        """Whether a Slurm job is still pending or running (one a run's lock names)."""
        state = self.cluster.states([job_id]).get(job_id)
        return state is not None and state.category in (PENDING, RUNNING)

    def _take_over(self) -> None:
        """Carry on the record of an earlier attempt, cancelling the jobs it left."""
        try:
            data = json.loads((self.run_dir / RECORD_FILE).read_text())
            self._earlier = list(data["jobs"])
        except (OSError, ValueError, KeyError, TypeError):
            return
        self._attempt = 1 + max(r.get("attempt", 1) for r in self._earlier)
        ids = [
            r["job_id"]
            for r in self._earlier
            if r.get("job_id") and r.get("state") != "COMPLETED"
        ]
        if not ids:
            return
        states = self.cluster.states(ids)
        live = [i for i, s in states.items() if s.category in (PENDING, RUNNING)]
        if live:
            self.cluster.cancel(live)
            self.say(f"Cancelled {len(live)} job(s) an earlier attempt left running.")
            states.update(self.cluster.states(live))
        for record in self._earlier:
            if record.get("job_id") in states:
                record["state"] = states[record["job_id"]].state
        self._write_record()

    def _set_aside(self, folder: Path) -> None:
        """Move an earlier attempt's folder for this step out of the way (lock held)."""
        if not folder.exists():
            return
        attempt = f"attempt{self._attempt - 1}"
        target = self.run_dir / "jobs" / "stopped" / attempt / folder.name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.move(str(folder), str(target))
        old = f"{folder.relative_to(self.run_dir)}{os.sep}"
        new = f"{target.relative_to(self.run_dir)}{os.sep}"
        for record in self._earlier:
            if str(record.get("folder", "")).startswith(old):
                record["folder"] = new + record["folder"][len(old) :]

    def __exit__(self, kind, error, traceback):
        self._halt()
        progress.clear()
        unfinished = [
            job.job_id
            for job in self._jobs
            if job.job_id
            and (job.state is None or job.state.category in (PENDING, RUNNING))
        ]
        if unfinished:
            live = self._still_live(unfinished)
            ids = unfinished if live is None else live
            try:
                if ids:
                    self.cluster.cancel(ids)
                if live is None:
                    self.say(f"Asked Slurm to cancel {len(ids)} job(s).")
                elif live:
                    self.say(f"Cancelled {len(live)} job(s) still on the cluster.")
                self._last_look(unfinished)
            except RuntimeError as e:
                self.say(f"Could not cancel job(s) {', '.join(ids)}: {e}")
        self._write_record()
        return False

    def _still_live(self, ids: list[str]) -> list[str] | None:
        """
        Those of `ids` Slurm says are pending or running (finished ones are not
        cancelled, nor counted), or None if Slurm cannot be asked.
        """
        try:
            states = self.cluster.states(ids)
        except RuntimeError:
            return None
        # one it does not know may be a job just submitted: cancel it too
        return [
            i
            for i in ids
            if i not in states or states[i].category in (PENDING, RUNNING)
        ]

    def _last_look(self, ids: list[str]) -> None:
        """Ask once more, so `jobs.json` says CANCELLED rather than what was last seen."""
        try:
            states = self.cluster.states(ids)
        except RuntimeError:
            return  # the record keeps what was last known
        for job in self._jobs:
            if job.job_id in states:
                job.state = states[job.job_id]

    # --- jobs -----------------------------------------------------------------------

    def _there(self, folder) -> str:
        """A folder of the run (here) as its copy on the cluster."""
        rest = Path(folder).relative_to(self.run_dir).as_posix()
        return self.there if rest == "." else posixpath.join(self.there, rest)

    def _other_nodes(self) -> list[str]:
        """The nodes to keep off, asked again at each step: a cluster can grow."""
        try:
            return self._ask(self.cluster.other_nodes)
        except RuntimeError:
            if self._exclude is None:  # without the list a job could run anywhere
                raise
            return self._exclude  # Slurm did not answer: the last step's

    def _new_job(self, model_id: str) -> Job:
        with self._lock:
            base = stage_folder(self.run_dir, self._number, self._label)
            seed = seed_id()
            name = model_id if seed is None else f"{seed}-{model_id}"
            folder, n = base / name, 2
            while folder.exists():  # a model called twice on one seed (chunks)
                folder, n = base / f"{name}-{n}", n + 1
            folder.mkdir(parents=True)
            return Job(self._label, model_id, folder, seed)

    def _run(self, job: Job) -> None:
        there = self._there(job.folder)
        self._ask(self.cluster.send, job.folder, there)
        exclude = self._exclude
        if exclude is None:  # a job outside any step
            exclude = self._exclude = self._other_nodes()
        argv = sbatch_argv(self.profile, job.model_id, job.name, there, exclude)
        # if the connection drops just as Slurm takes a job, a second one goes out:
        # both write the same whole file, so only a little time is lost
        [job.job_id] = self._ask(self.cluster.submit, [argv])
        with self._lock:
            self._jobs.append(job)
            self._write_record()
            if self._watcher is None:
                self._watcher = threading.Thread(
                    target=self._watch, name="chemsampler-slurm", daemon=True
                )
                self._watcher.start()
            while True:
                if self._failure is not None:
                    raise RuntimeError(self._failure)
                if job.failure is not None:
                    raise ModelFailed(job.failure)
                if self._stop.is_set():
                    raise RuntimeError("the run was stopped")
                if job.state is not None and job.state.category == DONE:
                    break
                self._lock.wait(timeout=1.0)
        self._collect(job)

    def _collect(self, job: Job) -> None:
        """Copy the job's output and logs back from the cluster."""
        there, deadline = self._there(job.folder), None
        while True:
            try:
                got = self._ask(self.cluster.receive, there, job.folder, _RESULTS)
            except Unreachable:
                raise
            except RuntimeError as e:
                got, error = [], e
            else:
                error = None
            if "output.csv" in got:
                return
            deadline = deadline or time.monotonic() + OUTPUT_GRACE_SECONDS
            if time.monotonic() > deadline:
                why = f" ({error})" if error else ""
                job.failure = (
                    f"{job.what}: Slurm job {job.job_id} completed but its output "
                    f"never appeared in {there}{why}; see {job.folder / 'slurm.err'}"
                )
                # an error is the cluster's (it did not answer), not the model's
                raise (RuntimeError if error else ModelFailed)(job.failure)
            if self._stop.wait(_OUTPUT_RETRY_SECONDS):
                raise RuntimeError("the run was stopped")

    def _watch(self) -> None:
        failing_since = None
        while not self._stop.is_set():
            with self._lock:
                live = [
                    j
                    for j in self._jobs
                    if j.failure is None
                    and (j.state is None or j.state.category in (PENDING, RUNNING))
                ]
            if live:
                try:
                    states = self._ask(self.cluster.states, [j.job_id for j in live])
                    failing_since = None
                except Unreachable:
                    return  # given up: `_ask` said so to every job
                except RuntimeError as e:
                    states = None
                    failing_since = failing_since or time.monotonic()
                    if time.monotonic() - failing_since >= _CHECK_FAILURES_SECONDS:
                        self._fail(f"could not check the jobs: {e}")
                with self._lock:
                    if states is not None:
                        self._update(live, states)
                        self._write_record()
                    self._report()
                    self._lock.notify_all()
            self._stop.wait(self._check_interval())

    def _check_interval(self) -> float:
        young = time.monotonic() - self._began < _FAST_FOR_SECONDS
        return _FAST_CHECK_SECONDS if young else _SLOW_CHECK_SECONDS

    def _update(self, live: list[Job], states: dict) -> None:
        """Take in what Slurm said (called with the lock held)."""
        for job in live:
            state = states.get(job.job_id)
            if state is None:
                job.unknown_since = job.unknown_since or time.monotonic()
                if time.monotonic() - job.unknown_since >= _UNKNOWN_SECONDS:
                    job.failure = f"{job.what}: Slurm no longer knows job {job.job_id}"
                continue
            job.unknown_since, job.state = None, state
            if state.category == FAILED:
                job.failure = self._failure_message(job)

    def _ask(self, call, *args):
        """Ask the cluster something, waiting for it while it cannot be reached."""
        while True:
            asked = time.monotonic()
            try:
                return call(*args)
            except Unreachable as e:
                self._wait_for_cluster(asked, e)

    def _wait_for_cluster(self, asked: float, error: Unreachable) -> None:
        """
        Try the cluster again until it answers. One thread tries, the others wait.

        Raises
        ------
        Unreachable
            If it has not answered after `max_wait` minutes.
        RuntimeError
            If the run was stopped meanwhile.
        """
        with self._trying:
            if self._failure is not None:
                raise Unreachable(self._failure)
            if self._stop.is_set():
                raise RuntimeError("the run was stopped")
            if self._answered > asked:  # another thread waited for it
                return
            since = time.monotonic()
            if self.max_wait:
                self.say(
                    f"The cluster cannot be reached; trying again for up to "
                    f"{self.max_wait:g} min. Its jobs go on. ({error})",
                    fg="yellow",
                )
            while time.monotonic() - since < self.max_wait * 60:
                if self._stop.wait(_TRY_AGAIN_SECONDS):
                    raise RuntimeError("the run was stopped")
                try:
                    self.cluster.call("true")
                except Unreachable as e:
                    error = e
                    continue
                self._answered = time.monotonic()
                lost = (self._answered - since) / 60
                self.say(f"The cluster answers again, after {lost:.0f} min.")
                return
            self._fail(f"the cluster could not be reached: {error}")
            raise Unreachable(self._failure)

    def _fail(self, message: str) -> None:
        with self._lock:
            if self._failure is None:
                self._failure = message
            self._lock.notify_all()

    def _failure_message(self, job: Job) -> str:
        state = job.state
        log = job.folder / "slurm.err"
        try:  # its logs, copied back
            self.cluster.receive(self._there(job.folder), job.folder, _RESULTS[1:])
        except RuntimeError:
            pass
        on = f" on {state.node}" if state.node else ""
        message = (
            f"{job.what}: Slurm job {job.job_id} ended {state.state}{on} "
            f"(exit code {state.exit_code or '?'}); log: {log}"
        )
        try:
            tail = log.read_text(errors="replace").strip().splitlines()[-10:]
        except OSError:
            tail = []
        return "\n".join([message, *tail])

    def _halt(self) -> None:
        self._stop.set()
        with self._lock:
            self._lock.notify_all()

    # --- what the user sees, and what the run folder keeps -------------------------

    def _stage_jobs(self) -> list[Job]:
        return [job for job in self._jobs if job.stage == self._label]

    def _minutes(self) -> str:
        return f"{int((time.monotonic() - self._began) // 60)} min"

    def _report(self) -> None:
        """Update the progress line with this step's counts (lock held)."""
        jobs = self._stage_jobs()
        if not jobs:
            return
        tally = {PENDING: 0, RUNNING: 0, DONE: 0, FAILED: 0}
        for job in jobs:
            if job.failure is not None:
                tally[FAILED] += 1
            else:
                tally[PENDING if job.state is None else job.state.category] += 1
        failed = f", {tally[FAILED]} failed" if tally[FAILED] else ""
        self._progress.show(
            f"{self._label}: {len(jobs)} job(s): {tally[PENDING]} waiting, "
            f"{tally[RUNNING]} running, {tally[DONE]} done{failed} ({self._minutes()})"
        )

    def _write_record(self) -> None:
        """`jobs.json`, kept current, so a run killed outright still leaves it."""
        with self._lock:
            jobs = list(self._jobs)
            records = list(self._earlier)
            for job in jobs:
                record = job.record()
                record["folder"] = str(job.folder.relative_to(self.run_dir))
                record["attempt"] = self._attempt
                records.append(record)
        if not records:
            return
        text = json.dumps({"profile": self.profile.name, "jobs": records}, indent=2)
        path = self.run_dir / RECORD_FILE
        path.with_suffix(".partial").write_text(text + "\n")
        os.replace(path.with_suffix(".partial"), path)


def prepare(
    name: str, inputs, run_dir, project: str, *, fetch_ids: str = "", say=progress.say
) -> SlurmExecutor:
    """
    Load profile `name` and check, before any job is sent, that this run can go
    to the cluster: the profile names `sif` and `work`, an image for every Hub
    model is in `sif`, and Slurm, singularity, the account, partition and nodes
    are there. RDKit annotators need nothing: they run here.

    The run's jobs go to `<work>/<project>/<run>` on the cluster, `project`
    being the project's name and `<run>` the run folder's (unique: it ends in
    the run's id). The images' records are kept as `executor.images`, by model id.
    `fetch_ids` are the ids the hint to fetch a missing image names, for models no
    project lists.

    Raises
    ------
    ValueError
        Listing every problem found; nothing has been submitted.
    """
    from ..hub.sif import find_images

    profile = load_profile(name)
    problems, images = [], {}
    for key, what in (
        ("sif", "the folder of the models' images"),
        ("work", "a folder for the jobs' files while a run lasts"),
    ):
        if getattr(profile, key) is None:
            problems.append(
                f"profile {name!r} has no '{key}': {what}, on the cluster "
                "(see docs/config.md)"
            )
    run_dir = Path(run_dir).absolute()
    there = posixpath.join(profile.work or "", project, run_dir.name)
    cluster = Cluster(profile)
    if not problems:
        try:
            problems += cluster.preflight(folders=[profile.sif], make=[there])
            if not problems and inputs.versions:
                images = find_images(
                    inputs.versions,
                    ClusterImages(cluster, profile.sif),
                    f"chemsampler fetch --hpc {name} {fetch_ids}".strip(),
                )
        except (RuntimeError, ValueError) as e:
            problems.append(str(e))
    if problems:
        raise ValueError(
            f"cannot run on the cluster of profile {name!r}:\n  - "
            + "\n  - ".join(problems)
        )
    executor = SlurmExecutor(profile, run_dir, there=there, cluster=cluster, say=say)
    executor.images = images
    return executor
