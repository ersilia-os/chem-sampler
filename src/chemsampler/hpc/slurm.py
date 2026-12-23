"""Talking to a Slurm cluster: its commands, and copying jobs' files to and fro.

Each call is one small command, run here with bash, or on the login node a
profile names with `ssh <host>`. Files travel as tar archives on the same
connection, so this machine never reads the cluster's disk. Reading what Slurm
answers is done by pure functions, so it can be tested without a cluster.
"""

import io
import json
import os
import shlex
import subprocess
import tarfile
import threading
from dataclasses import dataclass
from pathlib import Path, PurePosixPath

from .profiles import Profile

PENDING, RUNNING, DONE, FAILED = "pending", "running", "done", "failed"

#: `squeue` short states of a job still on its way to finishing.
_RUNNING_CODES = {"R", "CG"}

#: `sacct` states (first word) of a job that has not ended; anything not here or
#: COMPLETED means it ended without its result.
_SACCT_LIVE = {
    "PENDING": PENDING,
    "REQUEUED": PENDING,
    "RUNNING": RUNNING,
    "COMPLETING": RUNNING,
}

_SACCT_FIELDS = "JobID,State,NodeList,ElapsedRaw,ExitCode,Submit,Start,End"


@dataclass(frozen=True)
class JobState:
    """What Slurm says about one job."""

    job_id: str
    state: str  # Slurm's own word: PENDING, RUNNING, COMPLETED, TIMEOUT, ...
    category: str  # pending, running, done or failed
    node: str = ""
    elapsed: float | None = None  # seconds the job has run
    exit_code: str = ""
    submitted: str = ""
    started: str = ""
    ended: str = ""


def sbatch_argv(
    profile: Profile, model_id: str, name: str, folder: str, exclude=()
) -> list[str]:
    """
    The `sbatch` command for one job whose `job.sh` is in `folder` (on the
    cluster), kept off the nodes in `exclude` (see `Cluster.other_nodes`).
    """
    wants = profile.resources(model_id)
    argv = [
        "sbatch",
        "--parsable",
        f"--job-name={name}",
        "--nodes=1",
        "--ntasks=1",
        f"--cpus-per-task={wants['cpus']}",
        # a preempted job goes back to the queue; job.sh starts over cleanly
        "--requeue",
        f"--output={folder}/slurm.out",
        f"--error={folder}/slurm.err",
    ]
    for key in ("account", "partition", "qos"):
        if getattr(profile, key):
            argv.append(f"--{key}={getattr(profile, key)}")
    for key in ("mem", "time"):
        if wants[key]:
            argv.append(f"--{key}={wants[key]}")
    if exclude:  # not --nodelist, which asks for all the nodes it names
        argv.append(f"--exclude={','.join(exclude)}")
    argv.append(f"{folder}/job.sh")
    return argv


def parse_states(text: str) -> dict[str, JobState]:
    """
    Read what `Cluster.states` printed: `squeue` lines (`id|state|nodes`), a
    line `--`, then `sacct -P` lines. A job still in the queue is judged by
    `squeue` (a requeued job is back there), one that has left it by `sacct`.
    """
    lines = [line.strip() for line in text.splitlines()]
    cut = lines.index("--") if "--" in lines else len(lines)
    queued = {}
    for line in lines[:cut]:
        parts = line.split("|")
        if len(parts) == 3:
            queued[parts[0]] = (parts[1], parts[2])
    accounted = {}
    for line in lines[cut + 1 :]:
        parts = line.split("|")
        if len(parts) == 8 and "." not in parts[0]:  # allocations, not steps
            accounted[parts[0]] = parts
    states = {}
    for job_id in {*queued, *accounted}:
        _, word, node, elapsed, exit_code, submitted, started, ended = accounted.get(
            job_id, [job_id, "", "", "", "", "", "", ""]
        )
        word = word.split(" ")[0]  # "CANCELLED by 1234"
        if job_id in queued:
            code, queued_node = queued[job_id]
            category = RUNNING if code in _RUNNING_CODES else PENDING
            if word not in _SACCT_LIVE:  # sacct lags behind, or saw an old attempt
                word = code
            node = queued_node or node
        elif word == "COMPLETED":
            category = DONE
        else:
            category = _SACCT_LIVE.get(word, FAILED)
        states[job_id] = JobState(
            job_id=job_id,
            state=word,
            category=category,
            node="" if node in ("None assigned", "(null)") else node,
            elapsed=float(elapsed) if elapsed.isdigit() else None,
            exit_code=exit_code,
            submitted=_when(submitted),
            started=_when(started),
            ended=_when(ended),
        )
    return states


def _when(value: str) -> str:
    return "" if value in ("Unknown", "None", "") else value


class Unreachable(RuntimeError):
    """The cluster did not answer: ssh failed, not what it was asked to do."""


class Cluster:
    """The Slurm commands of one profile, and its files, here or on its login node."""

    #: ssh connections open at once (a login node limits sessions per connection).
    SESSIONS = 4

    def __init__(self, profile: Profile):
        self.profile = profile
        self._sessions = threading.BoundedSemaphore(self.SESSIONS)

    @property
    def here(self) -> bool:
        """Whether Slurm is on this machine: no `ssh`, or inside a cluster job."""
        return self.profile.ssh is None or bool(os.environ.get("SLURM_JOB_ID"))

    @property
    def where(self) -> str:
        return "this machine" if self.here else self.profile.ssh

    def call(self, command: str, data: bytes = b"") -> bytes:
        """Run a shell command where Slurm is, `data` as its input; its output."""
        if self.here:
            argv = ["bash", "-c", command]
        else:
            argv = ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=30"]
            # a connection lost midway ends after a minute instead of hanging
            argv += ["-o", "ServerAliveInterval=15", "-o", "ServerAliveCountMax=4"]
            argv += [self.profile.ssh, command]
        try:
            with self._sessions:
                done = subprocess.run(
                    argv, input=data, capture_output=True, check=False
                )
        except OSError as e:
            raise RuntimeError(f"could not reach {self.where}: {e}") from e
        if done.returncode != 0:
            said = (done.stderr or done.stdout).decode(errors="replace").strip()
            # 255 is ssh's own failure; a command's is passed on as it is
            lost = done.returncode == 255 and not self.here
            raise (Unreachable if lost else RuntimeError)(
                f"on {self.where}: {said[-400:] or 'it failed'}"
            )
        return done.stdout

    def shell(self, script: str) -> str:
        """Run a bash script where Slurm is; return what it printed."""
        return self.call("bash -s", script.encode()).decode(errors="replace")

    # --- Slurm --------------------------------------------------------------------

    def submit(self, argvs: list[list[str]]) -> list[str]:
        """Submit jobs (their `sbatch_argv`); return their ids, in order."""
        out = self.shell("set -e\n" + "\n".join(shlex.join(a) for a in argvs) + "\n")
        ids = [line.split(";")[0].strip() for line in out.splitlines() if line.strip()]
        if len(ids) != len(argvs):
            raise RuntimeError(f"sbatch on {self.where} answered {out.strip()!r}")
        return ids

    def states(self, job_ids: list[str]) -> dict[str, JobState]:
        """What Slurm says about these jobs; a job it does not know is left out."""
        ids = shlex.quote(",".join(job_ids))
        script = (
            f"squeue -h -j {ids} -o '%i|%t|%N' 2>/dev/null || true\n"
            "echo --\n"
            f"sacct -n -X -P -j {ids} -o {_SACCT_FIELDS} 2>/dev/null || true\n"
        )
        return parse_states(self.shell(script))

    def cancel(self, job_ids: list[str]) -> None:
        self.shell("scancel " + " ".join(shlex.quote(i) for i in job_ids) + "\n")

    def other_nodes(self) -> list[str]:
        """
        The nodes of the profile's partition (of the cluster, without one) that
        are not in its `nodes`: what its jobs must exclude to run only on those.

        Raises
        ------
        RuntimeError
            If Slurm does not list the partition's nodes, or none of `nodes` is
            one of them. Jobs must not go out then: they could run anywhere.
        """
        nodes, partition = self.profile.nodes, self.profile.partition
        if not nodes:
            return []
        of = f" -p {shlex.quote(partition)}" if partition else ""
        listed = set(self.shell(f"sinfo -h -N{of} -o %N\n").split())
        if not listed & set(nodes):
            raise RuntimeError(
                f"on {self.where}: Slurm lists none of the nodes {', '.join(nodes)}"
                + (f" in partition {partition}" if partition else "")
            )
        return sorted(listed - set(nodes))

    def preflight(self, folders=(), make=()) -> list[str]:
        """
        Problems that would stop jobs from running, one line each (none: ready):
        missing Slurm commands or singularity, an unknown account, partition or
        node, a folder of `folders` that is not there, one of `make` that cannot
        be made.
        """
        profile = self.profile
        lines = [
            "for c in sbatch squeue sacct scancel sinfo singularity; do",
            '  command -v "$c" >/dev/null || echo "command not found on the cluster: $c"',
            "done",
        ]
        if profile.partition:
            p = shlex.quote(profile.partition)
            lines.append(
                f'[ -n "$(sinfo -h -p {p} -o %P 2>/dev/null)" ] '
                f"|| echo {shlex.quote(f'no partition {profile.partition}')}"
            )
        if profile.account:
            a = shlex.quote(profile.account)
            lines.append(
                f'[ -n "$(sacctmgr -n -P show assoc user=$USER account={a} '
                f'format=account 2>/dev/null)" ] '
                f"|| echo {shlex.quote(f'you have no Slurm account {profile.account}')}"
            )
        of = f" -p {shlex.quote(profile.partition)}" if profile.partition else ""
        where = f" in partition {profile.partition}" if profile.partition else ""
        for node in profile.nodes:
            n = shlex.quote(node)
            lines.append(
                f'[ -n "$(sinfo -h{of} -n {n} -o %N 2>/dev/null)" ] '
                f"|| echo {shlex.quote(f'no node {node}{where}')}"
            )
        for folder in folders:
            f = shlex.quote(str(folder))
            lines.append(
                f"[ -d {f} ] || echo {shlex.quote(f'no folder {folder} on the cluster')}"
            )
        for folder in make:
            f = shlex.quote(str(folder))
            lines.append(
                f"mkdir -p {f} 2>/dev/null "
                f"|| echo {shlex.quote(f'cannot make {folder} on the cluster')}"
            )
        return [
            line for line in self.shell("\n".join(lines) + "\n").splitlines() if line
        ]

    # --- files ------------------------------------------------------------------------

    def send(self, folder, there: str) -> None:
        """Copy the files of `folder` (here) into `there` (on the cluster), made anew."""
        buffer = io.BytesIO()
        with tarfile.open(fileobj=buffer, mode="w") as tar:
            for path in sorted(Path(folder).iterdir()):
                if path.is_file():
                    tar.add(path, arcname=path.name)
        q = shlex.quote(there)
        self.call(f"rm -rf {q} && mkdir -p {q} && tar -xf - -C {q}", buffer.getvalue())

    def read(self, there: str, names, needs=None) -> dict[str, bytes]:
        """
        The files `names` of folder `there` that exist, by name; one whose name
        `needs` maps to another file is read only if that file exists too.
        """
        needs = needs or {}
        tests = []
        for name in names:
            test = f"[ -f {shlex.quote(name)} ]"
            if name in needs:
                test += f" && [ -f {shlex.quote(needs[name])} ]"
            tests.append(f"{test} && printf '%s\\n' {shlex.quote(name)}")
        script = "; ".join(tests) if tests else "true"
        q = shlex.quote(there)
        data = self.call(
            f"cd {q} 2>/dev/null || exit 0; {{ {script}; }} | tar -cf - -T -"
        )
        found = {}
        if not data:
            return found
        with tarfile.open(fileobj=io.BytesIO(data)) as tar:
            for member in tar.getmembers():
                if member.isfile() and member.name in names:
                    found[member.name] = tar.extractfile(member).read()
        return found

    def receive(self, there: str, folder, names) -> list[str]:
        """Copy the files `names` of `there` that exist into `folder`; their names."""
        found = self.read(there, names)
        for name, data in found.items():
            (Path(folder) / name).write_bytes(data)
        return sorted(found)

    def write(self, path: str, text: str) -> None:
        """Write a text file on the cluster, whole or not at all."""
        q = shlex.quote(path)
        partial = shlex.quote(path + ".partial")
        parent = shlex.quote(str(PurePosixPath(path).parent))
        self.call(
            f"mkdir -p {parent} && cat > {partial} && mv {partial} {q}", text.encode()
        )

    def remove(self, there: str) -> None:
        """Delete a folder (or file) on the cluster."""
        self.call(f"rm -rf {shlex.quote(there)}")


class ClusterImages:
    """
    A cluster's folder of images (a profile's `sif`), read and written over
    ssh; the same interface as `chemsampler.hub.sif.ImageFolder`.
    """

    def __init__(self, cluster: Cluster, folder: str):
        self.cluster = cluster
        self.folder = folder

    @property
    def where(self) -> str:
        return self.folder

    def records(self, names) -> dict[str, dict]:
        """The record of each image of `names` that is there with its record."""
        files = {f"{name}.json": name for name in names}
        found = self.cluster.read(self.folder, list(files), needs=files)
        records = {}
        for file, data in found.items():
            try:
                records[files[file]] = json.loads(data)
            except ValueError:
                continue  # a broken record counts as none: fetch writes it again
        return records

    def save(self, name: str, record: dict) -> None:
        text = json.dumps(record, indent=2) + "\n"
        self.cluster.write(f"{self.folder.rstrip('/')}/{name}.json", text)

    def listing(self) -> dict[str, dict]:
        """Every image there with its record, by file name."""
        q = shlex.quote(self.folder)
        names = self.cluster.shell(
            f"cd {q} 2>/dev/null && ls -1 | grep '[.]sif$' || true\n"
        )
        return self.records(sorted(names.split()))

    def delete(self, name: str) -> None:
        """Delete an image and its record (a record first: a half delete is no image)."""
        path = shlex.quote(f"{self.folder.rstrip('/')}/{name}")
        self.cluster.call(f"rm -f {path}.json && rm -f {path}")
