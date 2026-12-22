"""One cluster job: its folder in the run, and the `job.sh` a node runs.

The folder is written here, in the run's folder, then copied to the cluster
(`Cluster.send`); `job.sh` names the cluster's copy.

A node needs only singularity: a Hub model runs from its SIF image, as
`HubModel` does here, with the job's folder bound in. The output is written under
another name and renamed when complete, so a job that is preempted and starts
over never leaves half a file behind.
"""

import re
import shlex
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

from ..hub import sif
from .slurm import JobState

#: The image starts with a clean environment: the job's CPUs are passed in.
_THREADS = {
    name: "$threads"
    for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS")
}

_HEADER = """#!/bin/bash
# Written by chemsampler: {what}, on {count} molecule(s).
set -euo pipefail
threads=${{SLURM_CPUS_PER_TASK:-1}}
cd {folder}
rm -f output.csv output.partial.csv
"""


@dataclass
class Job:
    """A model call sent to the cluster, and what Slurm last said about it."""

    stage: str  # e.g. "Round 1 · sampling"
    model_id: str  # a Hub model id, or `mw` / `qed` / `tanimoto`
    folder: Path
    seed: str | None = None  # the seed it is about, `s0` (none for a fetch)
    job_id: str | None = None
    state: JobState | None = None
    #: Since when Slurm has not known the job (just submitted, or lost), if it does not.
    unknown_since: float | None = None
    #: Why it failed, once it has.
    failure: str | None = None

    @property
    def name(self) -> str:
        """
        The Slurm job name: the seed's id and the model's without `eos`,
        `s0-9p57`, short enough for `squeue`'s 8 characters. A job of no seed
        (fetch) is the model alone: `9p57`.
        """
        model = self.model_id.removeprefix("eos")
        return model if self.seed is None else f"{self.seed}-{model}"

    @property
    def what(self) -> str:
        """The job as messages name it: `eos9p57`, or `eos9p57 on s0`."""
        on = "" if self.seed is None else f" on {self.seed}"
        return f"{self.model_id}{on}"

    def record(self) -> dict:
        """What `jobs.json` keeps about the job."""
        s = self.state
        return {
            "stage": self.stage,
            "seed": self.seed,
            "model": self.model_id,
            "job_id": self.job_id,
            "state": None if s is None else s.state,
            "node": None if s is None else s.node or None,
            "submitted": None if s is None else s.submitted or None,
            "started": None if s is None else s.started or None,
            "ended": None if s is None else s.ended or None,
            "elapsed_seconds": None if s is None else s.elapsed,
            "exit_code": None if s is None else s.exit_code or None,
            "folder": str(self.folder),
        }


def stage_folder(run_dir, number: int, label: str) -> Path:
    """`jobs/<NN>-<label as a word>`: e.g. `jobs/02-round1-sampling`."""
    word = (
        re.sub(r"[^a-z0-9]+", "-", label.lower()).strip("-").replace("round-", "round")
    )
    return Path(run_dir) / "jobs" / f"{number:02d}-{word}"


def write_model_job(
    job: Job, model, smiles_list: list[str], record: dict, images: str, there: str
) -> None:
    """
    The input and `job.sh` of a Hub model's job, which runs its image from
    `images` (the cluster's folder; `record` is the image's) in `there`, the
    job's folder on the cluster.
    """
    image = f"{images.rstrip('/')}/{sif.image_name(model.model_id, model.version)}"
    _write_input(job, smiles_list)
    q = shlex.quote
    script = _HEADER.format(
        what=model.model_id, count=len(smiles_list), folder=q(there)
    )
    argv = sif.run_argv(
        image, record["framework"], there, "output.partial.csv", env=_THREADS
    )
    variables = argv.index("--env") + 1  # double quotes: bash expands $threads
    script += (
        " ".join(f'"{a}"' if k == variables else q(a) for k, a in enumerate(argv))
        + "\n"
    )
    _finish_script(job, script)


def write_script_job(job: Job, body: str, there: str) -> None:
    """
    The `job.sh` of a job that runs a shell script of chemsampler's own (an
    image download) in `there`, the job's folder on the cluster: `body` writes
    `output.partial.csv`. Nothing is put on PATH.
    """
    job.folder.mkdir(parents=True, exist_ok=True)
    script = (
        f"#!/bin/bash\n# Written by chemsampler: {job.model_id}.\n"
        "set -uo pipefail\n"
        f"cd {shlex.quote(there)} || exit 1\n"
        "rm -f output.csv output.partial.csv\n"
    )
    _finish_script(job, script + body)


def _write_input(job: Job, smiles_list: list[str]) -> None:
    job.folder.mkdir(parents=True, exist_ok=True)
    # the same input file a local run writes for run.sh
    pd.DataFrame({"smiles": smiles_list}).to_csv(job.folder / "input.csv", index=False)


def _finish_script(job: Job, script: str) -> None:
    script += "mv output.partial.csv output.csv\n"
    path = job.folder / "job.sh"
    path.write_text(script)
    path.chmod(0o755)
