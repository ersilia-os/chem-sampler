"""Running a whole `chemsampler run` on a Slurm cluster (`run --hpc NAME`).

A job is always one seed and one model. Each round, every seed goes to every
sampler, all in parallel; once all are done, each seed's candidates go to every Hub
annotator (RDKit scores are computed here), and the round is ranked as a local run
would.
The run itself stays on this machine and reaches the cluster over ssh, copying
each job's files there and its results back (see `executor`). The profiles are
under `clusters` in `config.json` in chemsampler's folder (see `profiles`).
"""

from .executor import SlurmExecutor, prepare
from .profiles import Profile, load_profile

__all__ = [
    "Profile",
    "SlurmExecutor",
    "load_profile",
    "prepare",
]
