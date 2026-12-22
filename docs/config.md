# This machine's settings, and running on a Slurm cluster

`chemsampler run` runs every model of a run as a Slurm job, on the cluster your
`config.json` names as `default` (or another with `--hpc NAME`). With `--local`,
every seed and model runs on the machine you are on, one after another, which may be
slow.
Without a cluster profile, a command stops and says to write one or pass
`--local`.

chemsampler itself, the project and its results stay on your machine. It reaches
the cluster only over `ssh`: each job's files are copied to the cluster, the job
runs there, and its output and logs are copied back. Your machine never reads
the cluster's disk, and the cluster never needs chemsampler installed.

## What a round does

A job is always one seed and one model.

1. **Sampling:** one job per seed-sampler pair, all sent at once. In round 1, every
   input with every sampler; later, the round's new seeds with every sampler, plus the
   earlier pairs worth repeating.
2. **Scoring:** when all of them are done, the molecules no earlier round has scored go
   to every Hub annotator, one job per seed and annotator; one that two seeds share is
   scored once. The RDKit ones (`mw`, `qed`, `tanimoto`) are computed by chemsampler
   itself, here, in seconds.
3. **Choosing:** when all of them are done, the best molecules of the whole run become
   the next round's new seeds, and the best pairs are picked to run again.

The README's [What a run does](../README.md#what-a-run-does) has the rules and the
options that set how many.

The seeds themselves are scored first, as round 0. The terminal shows one line that
updates in place while a step's jobs wait and run, then one that stays per round:

```
Round 1 · sampling: 2 job(s): 1 waiting, 1 running, 0 done (3 min)
Round 1: best 48.14 from s0 (eos633t), improved from -5.177; 199 compounds, 199 new
```

In a file (`chemsampler run > run.log`), the first is written every 5 minutes at most,
and each step ends with `Round 1 · sampling: 2 job(s) done (5 min)`.

Each step waits in the cluster's queue, so a run is worth sending when its models
are slow; fast models can finish sooner locally.

## The settings file: `config.json`

Everything that depends on the machine lives in one file, `config.json`, in
chemsampler's folder (`$CHEMSAMPLER_HOME`, or `~/.chemsampler`). It is yours,
not part of a project or of chemsampler, since it names hosts and nodes.
`chemsampler config --new` writes one to start from, and never over one that is there:

```bash
chemsampler config --new                                    # write an example, then edit it
chemsampler config                                          # show what it says
chemsampler config --check                                  # check the default cluster over ssh
chemsampler config --check --job                            # and with one short job on a node
chemsampler config --check --local                          # or this machine, for --local runs
```

```json
{
  "default": "mycluster",
  "sif": "/data/me/sif",
  "clusters": {
    "mycluster": {
      "ssh": "login.example.org",
      "account": "mylab", "partition": "cpu", "qos": "normal",
      "nodes": ["node01", "node02"],
      "cpus": 4, "mem": "8G", "time": "01:00:00",
      "models": {"eos8nyg": {"mem": "16G"}},
      "sif": "/shared/sif",
      "work": "/home/me/chemsampler-work"
    }
  }
}
```

| Top-level key | What it does |
|---|---|
| `clusters` | The cluster profiles, by name (below). |
| `default` | The profile used without `--hpc NAME` or `--local`. A file with one profile needs none. |
| `sif` | Where the images of `--local` runs go, on this machine (an absolute path). Optional: `$CHEMSAMPLER_HOME/sif` by default. |

Each profile:

| Key | What it does |
|---|---|
| `ssh` | Host (or `~/.ssh/config` alias) of a login node with Slurm. Keys only: it runs with `BatchMode=yes`. Leave it out when chemsampler runs where Slurm does. |
| `account` | `--account` for every job. |
| `partition` | `--partition` for every job. |
| `qos` | `--qos` for every job. |
| `nodes` | The nodes jobs may go to, all in `partition`. Each job starts on whichever is free first: every other node of the partition is excluded (`--exclude`), from the list Slurm gives (`sinfo`) at the start of each step. If Slurm does not give it, no job is sent. Without `nodes`, a job can run on any node. |
| `cpus` | `--cpus-per-task` (default 1). The thread limits of the job (`OMP_NUM_THREADS` and others) follow it. |
| `mem`, `time` | `--mem` and `--time`, as Slurm takes them (`"8G"`, `"01:00:00"`). |
| `models` | Resources per model, e.g. `{"eos8nyg": {"mem": "16G", "cpus": 4}}`. |
| `sif` | **Needed.** The folder with the models' SIF images, on the cluster (an absolute path). `chemsampler fetch` fills it, one job per image. It can be shared by every project and every user of the cluster. |
| `work` | **Needed.** A folder on the cluster (an absolute path) for the jobs' files. Each run uses `<work>/<project>/<run>/` (the project's folder name and the run folder's name, which ends in the run's id), made when the run starts and deleted when it finishes; a run that stops leaves its folder for a look, until `resume` finishes it. Fetches use `<work>/.fetch/`. |

The `hpc.json` of earlier versions is no longer read: rename it `config.json`
and put its profiles under `clusters`. Profile keys `mount`, `env` and `driver`
are refused.

`chemsampler config --check [--hpc NAME]` runs the checks of the next section
over ssh, without sending a job, makes `work` if it is missing, and counts the
images in `sif`. It also lists the folders left in `work` (`<project>/<run>`
and `.fetch/<stamp>`), with their date and size: finished runs and fetches
delete their own, so these are runs that stopped or failed, or are still going.
Finish one with `chemsampler resume <id>`, or delete it by hand.

Those checks run where `ssh` lands, usually a login node. `--check --job` also
sends one short job, as a run would (same account, partition, node choice), and
waits for it: it checks that a node sees `sif` and `work`, and that `singularity`
starts an image there (the smallest in `sif`). It checks the one node it ran on.

`chemsampler config --check --local` checks this machine instead: `singularity`
(Apptainer provides it), `curl` and `sha256sum`, and the local `sif` folder
(made if missing).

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
`images` entry each image's release and sha256) and the tables (see the README), a
cluster run writes:

- `jobs.json`: every job, with its step, seed, model, Slurm id, state, node, submit,
  start and end times, run time and exit code;
- `jobs/<NN>-round<r>-<step>/<seed>-<model>/`: the job's `input.csv`, `job.sh`, and,
  copied back, `output.csv` and Slurm's `slurm.out` and `slurm.err`.

Jobs are named `<seed>-<model>`, the model id without `eos` (e.g. `s0-9p57`),
so `squeue -u $USER` shows which seed and model each one is in its 8 characters;
the job's folder names its round. The run checks its jobs every 10 s during the
first 5 minutes of a step (most jobs take seconds), then every 60 s. Each check,
copy and submission is one `ssh` call; at most four run at once. An `ssh`
`ControlMaster` in `~/.ssh/config` makes them almost free.

## When things go wrong

Every round is saved as soon as it is ranked, so a stopped run is never lost:
`chemsampler resume` continues it (see below).

- **A sampler's job fails** (an error, a time limit, out of memory): it is reported, with
  the model, the seed and the end of its `slurm.err`, and the run goes on without it
  (`failed` in `pairs.csv`). If every sampler job of a round fails, the run stops.
- **An annotator's job fails**: the run stops, since the round cannot be ranked. The other
  jobs of the step are cancelled and the finished rounds are written.
- **Ctrl-C** (or SIGTERM): every job of the run Slurm still has pending or running
  is cancelled (`scancel`), and the finished rounds are written.
- **Preemption**: jobs are submitted with `--requeue`. A preempted job goes back
  to the queue and starts over; its output is only renamed into place when it is
  complete, so a half-written file is never read.
- **The terminal closes**: chemsampler is the one waiting for the jobs, so the run
  stops with it and its jobs carry on alone. Start long runs inside `tmux` or
  `screen`. If it happens anyway, `resume` cancels what the run left on the
  cluster before going on.
- **The connection drops** (VPN or ssh down): the run says so and waits, trying again
  every 20 s for up to an hour (`run --max-wait`, in minutes); its jobs go on
  meanwhile. After that it stops, and `resume` continues it once the cluster answers
  again. If Slurm itself does not answer, the run stops after 3 minutes. A job Slurm
  has not known for 10 minutes counts as failed.

## Resuming a run

`chemsampler resume [RUN]` (the latest run by default; RUN is the run's folder
or its id, `a3f9c2`) continues a run with the
inputs and options it started with, including its profile:

- The rounds it finished are read back from their `round<n>.csv`; no job is sent
  for them, and every choice that followed them (new seeds, repeated pairs) comes out
  as before.
- The round it was in is run again whole. Its old job folders move to
  `jobs/stopped/attempt<n>/`, and `jobs.json` keeps every attempt's jobs.
- Jobs an earlier attempt left on the cluster are cancelled first.
- A finished run goes on with a higher limit: `--n-rounds` (the rounds in all, those
  done included) if it did all its rounds, `--max-stale-rounds` if it stopped for lack
  of improvement. The result is that of a run started with those numbers. No other
  option can change, since the rounds already done depend on them; a run that met its
  cutoff has nothing to go on for.
- An id that is not there lists the project's runs: their state, rounds and best score.
- `run.lock` in the run folder says who runs it. `resume` refuses a run that is
  still going and says how to stop it.
