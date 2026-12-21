# Running on a Slurm cluster

`chemsampler run` runs every model of a run as a Slurm job, on the cluster your
`hpc.json` names as `default` (or another with `--hpc NAME`). With `--local`,
models run on the machine you are on, one after another: supported, but slow.
Without an `hpc.json`, a command stops and says to write one or pass `--local`.

chemsampler itself, the project and its results stay on your machine. It reaches
the cluster only over `ssh`: each job's files are copied to the cluster, the job
runs there, and its output and logs are copied back. Your machine never reads
the cluster's disk, and the cluster never needs chemsampler installed.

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
(`$CHEMSAMPLER_HOME`, or `~/.chemsampler`): it is yours, not part of a project
or of chemsampler. Copy [`hpc.example.json`](hpc.example.json) there and edit
it. The top-level key `default` names the profile used without `--hpc` (a file
with one profile needs none).

| Key | What it does |
|---|---|
| `ssh` | Host (or `~/.ssh/config` alias) of a login node with Slurm. Keys only: it runs with `BatchMode=yes`. Leave it out when chemsampler runs where Slurm does. |
| `account` | `--account` for every job. |
| `partition` | `--partition` for every job. |
| `qos` | `--qos` for every job. |
| `nodes` | The nodes jobs may go to. Each step of a round asks Slurm (`sinfo`) which has the most idle CPUs and sends all its jobs there, as `--nodelist` with one node. Without `nodes`, Slurm places the jobs. |
| `cpus` | `--cpus-per-task` (default 1). The thread limits of the job (`OMP_NUM_THREADS` and others) follow it. |
| `mem`, `time` | `--mem` and `--time`, as Slurm takes them (`"8G"`, `"01:00:00"`). |
| `models` | Resources per model, e.g. `{"eos8nyg": {"mem": "16G", "cpus": 4}}`. |
| `sif` | **Needed.** The folder with the models' SIF images, on the cluster (an absolute path). `chemsampler fetch` fills it, one job per image. It can be shared by every project and every user of the cluster. |
| `work` | **Needed.** A folder on the cluster (an absolute path) for the jobs' files while a run lasts: `<work>/<project>/<run>/`. It is deleted when the run finishes; a scratch disk suits it. |

Profiles of chemsampler 0.1 with `mount`, `env` or `driver` are refused: remove
those keys.

## Before the first job

`run` checks and lists every problem before submitting anything:

- the profile has `sif` and `work`, and the run's folder in `work` can be made;
- every Hub model has its image and record in `sif` (`chemsampler fetch` makes
  both);
- Slurm's commands and `singularity` (or Apptainer) are there, you have the
  account, and the partition and nodes exist.

A job runs its model's image with `singularity exec --cleanenv`, binding only
the job's folder (its input and output are there; the model's code is in the
image), and passes the job's CPUs in as `OMP_NUM_THREADS`, `MKL_NUM_THREADS` and
`OPENBLAS_NUM_THREADS`.

## What a run leaves in its folder

Besides the usual `inputs.json` (whose `run` entry names the profile, and whose
`images` entry each image's release and sha256) and, in each seed's folder
(`seed<k>/`), `summary.csv` and `round<n>.csv`, a cluster run writes in each
seed's folder:

- `jobs.json`: every job, with its step, model, Slurm id, state, node, submit,
  start and end times, run time and exit code;
- `jobs/<NN>-round<r>-<step>/<model>/`: the job's `input.csv`, `job.sh`, and,
  copied back, `output.csv` and Slurm's `slurm.out` and `slurm.err`.

Jobs are named `<model>-r<round>` (e.g. `eos9p57-r1`), so `squeue -u $USER` shows
which model and round each one is. The run checks its jobs every 10 s during the
first 5 minutes of a step (most jobs take seconds), then every 60 s. Each check,
copy and submission is one `ssh` call; at most four run at once. An `ssh`
`ControlMaster` in `~/.ssh/config` makes them almost free.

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
- **The connection drops** (VPN, ssh or Slurm down): the run stops after 3
  minutes of failed checks, and a job Slurm has not known for 10 minutes counts
  as lost. `resume` continues it once the cluster answers again.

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
  still going and says how to stop it.
