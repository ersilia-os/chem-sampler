# Running on a Slurm cluster

`chemsampler run` runs every model of a run as a Slurm job, on the cluster your
`hpc.json` names as `default` (or another with `--hpc NAME`). With `--local`,
models run on the machine you are on, one after another: supported, but slow.
Without an `hpc.json`, a command stops and says to write one or pass `--local`.

## What a round does

1. The similarity models and the generative models start together, one job each,
   on the current best molecule.
2. When all of them are done, their candidates are put together (as a local run
   does).
3. Every Hub annotator starts, one job each; the RDKit ones (`mw`, `qed`,
   `tanimoto`) are computed by chemsampler itself, here, in seconds.
4. When all of them are done, the round is ranked and its best molecule seeds the
   next round.

The seed itself is scored first, as round 0. With several seeds, each is climbed
in turn, in its own folder of the run. The terminal shows one line whenever
the jobs of a step change state:

```
Round 1 · sampling: 2 job(s): 1 PD, 1 R, 0 done (3 min)
Round 1 · sampling: 2 job(s) done (5 min)
```

Each step waits in the cluster's queue, so a run is worth sending when its models
are slow; fast models can finish sooner locally.

## The profile

`hpc.json` maps profile names to clusters. It lives in chemsampler's folder
(`$CHEMSAMPLER_HOME`, or `~/.chemsampler`): it is yours, not part of a project or of chemsampler. Copy
[`hpc.example.json`](hpc.example.json) there and edit it. The top-level key
`default` names the profile used without `--hpc` (a file with one profile needs
none). Every key of a profile is optional.

| Key | What it does |
|---|---|
| `ssh` | Host (or `~/.ssh/config` alias) of a login node with Slurm. Leave it out when chemsampler runs where `sbatch` does. Keys only: it runs with `BatchMode=yes`. |
| `partition` | `--partition` for every job. |
| `qos` | `--qos` for every job. |
| `nodes` | List of nodes, passed as `--nodelist` with `--nodes=1`, so that a job may run on any of them. |
| `cpus` | `--cpus-per-task` (default 1). The thread limits of the job (`OMP_NUM_THREADS` and others) follow it. |
| `mem`, `time` | `--mem` and `--time`, as sbatch takes them (`"8G"`, `"01:00:00"`). |
| `models` | Resources per model, e.g. `{"eos8nyg": {"mem": "16G"}, "qed": {"cpus": 1}}`. |
| `sif` | The folder with the models' SIF images, at a path the nodes see. Needed to fetch and to run; `chemsampler fetch` fills it, one job per image. It can be shared by every project and every user of the cluster. |
| `mount` | `{"local": "/mnt/cluster", "cluster": "/home/me"}` when this machine sees the cluster's files under another folder. Paths under `local` are given to Slurm under `cluster`. Leave it out when the paths are the same. |
| `env` | For `--detach`: an environment with chemsampler, at a path the nodes see. |
| `driver` | For `--detach`: the run's own job, any of `partition`, `qos`, `nodes`, `cpus`, `mem`, `time`. By default the profile's partition, QoS, nodes and `time`, 1 CPU and `2G`; give it a `time` long enough for a whole run. |

Several profiles can live in the same file; `default` is used unless a run says
`--hpc NAME`.
Inside a cluster job `ssh` is never used, so the same profile serves the machine
you start from and the run's own job.

## Before the first job

`run --hpc` checks and lists every problem before submitting anything:

- the profile has a `sif` folder, with every model's image and its record
  (`chemsampler fetch` makes both);
- Slurm's commands answer, and the partition and nodes exist;
- the run's folder and the images' folder are visible from the cluster.

The cluster has to see the same files: put the project on a shared filesystem.
If this machine sees that filesystem under another folder (an `sshfs` or NFS
mount), say so in the profile with `mount`: chemsampler reads and writes through
the local folder and gives Slurm the cluster's paths. The nodes need only
`singularity` (or Apptainer). A job runs its model's image with
`singularity exec --cleanenv`, binding only the job's folder (its input and
output are there; the model's code is in the image), and passes the job's CPUs
in as `OMP_NUM_THREADS`, `MKL_NUM_THREADS` and `OPENBLAS_NUM_THREADS`. The RDKit
annotators never go to the cluster, so their scores equal a local run's.

## What a run leaves in its folder

Besides the usual `inputs.json` (whose `run` entry names the profile) and, in
each seed's folder (`seed<k>/`), `summary.csv` and `round<n>.csv`, a cluster run
writes in each seed's folder:

- `jobs.json`: every job, with its step, model, Slurm id, state, node, submit,
  start and end times, run time and exit code;
- `jobs/<NN>-round<r>-<step>/<model>/`: the job's `input.csv`, `job.sh`,
  `output.csv`, and Slurm's `slurm.out` and `slurm.err`.

Jobs are named `<model>-r<round>` (e.g. `eos9p57-r1`), so `squeue -u $USER` shows
which model and round each one is.

The run checks its jobs every 10 s during the first 5 minutes of a step (most
jobs take seconds), then every 60 s.

## When things go wrong

Every round is saved as soon as it is ranked, so a stopped run is never lost:
`chemsampler resume` continues it (see below).

- **A job fails** (an error, a time limit, out of memory): the run stops. The other
  jobs of the step are cancelled, the error names the model and the end of its
  `slurm.err`, and the finished rounds are written.
- **Ctrl-C** (or SIGTERM): every job of the run Slurm still has pending or running
  is cancelled (`scancel`), and the finished rounds are written.
- **Preemption**: jobs are submitted with `--requeue`. A preempted job goes back
  to the queue and starts over; its output is only renamed into place when it is
  complete, so a half-written file is never read.
- **The terminal closes**: chemsampler is the one waiting for the jobs, so the run
  stops with it and its jobs carry on alone. Start long runs inside `tmux` or
  `screen`. If it happens anyway, `resume` cancels what the run left on the
  cluster before going on.
- **Slurm cannot be reached** (ssh or Slurm down): the run stops after 3 minutes
  of failed checks, and a job Slurm has not known for 10 minutes counts as lost.

## The run itself as a job (`--detach`)

`run --hpc NAME --detach` checks everything a run checks, makes the run's
folder, and sends one small job that runs `chemsampler resume` on it; then it
returns, printing the job id and how to follow, stop and continue the run.
Nothing then depends on the machine you started from or on your connection to
it.

- **Follow it:** `tail -f runs/<run>/run.log`, from any machine that sees the
  project. Each start of the job adds to the log, with a header line.
- **Preemption:** the job is submitted with `--requeue`. Preempted, it receives
  SIGTERM, cancels the run's jobs and goes back to the queue; when it starts
  again it resumes the run from its finished rounds. Killed outright, the next
  start cancels what it left.
- **Stop it:** `scancel <job id>`; the run stops as with Ctrl-C.
  `chemsampler resume RUN --detach` sends it again, `resume RUN` runs it in your
  terminal.
- **The environment** (`env`) needs chemsampler and its dependencies; build it
  with conda on a path the nodes see. If it is an editable install of a clone,
  a job that starts again runs the clone's code as it is then.

## Resuming a run

`chemsampler resume [RUN]` (the latest run by default) continues a run with the
inputs and options it started with, including its profile:

- The rounds it finished are read back from their `round<n>.csv`; no job is sent
  for them, and every choice that followed them (winners, stages, steps) comes out
  as before.
- The round it was in is run again whole. Its old job folders move to
  `jobs/stopped/attempt<n>/`, and `jobs.json` keeps every attempt's jobs.
- Jobs an earlier attempt left on the cluster are cancelled first.
- `run.lock` in the run folder says who runs it. `resume` refuses a run that is
  still going (a live process, a Slurm job running it, or its own `--detach` job
  still waiting in the queue) and says how to stop it.
