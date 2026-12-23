# Sampling chemical space around a molecule

ChemSampler generates and ranks new candidate molecules around a seed compound, using generative and similarity-search models from the [Ersilia Model Hub](https://ersilia.io/model-hub). It is developed and maintained by the [Ersilia Open Source Initiative](https://ersilia.io).

> A legacy version of ChemSampler is available in the archived [`chem-sampler-legacy`](https://github.com/ersilia-os/chem-sampler-legacy) repository.

## Status

:construction: Early development. The pipeline below works, but the API is unstable.

## Installation

Clone the repository first, then create the environment from inside the clone (the editable install points at it):

```bash
git clone https://github.com/ersilia-os/chem-sampler.git
cd chem-sampler
conda create -n chemsampler python=3.10
conda activate chemsampler
pip install -e .
```

To also run the test suite, install with the `dev` extra: `pip install -e ".[dev]"`.

## Getting started

An analysis is a **project**: a folder with its inputs and its results. The
models are not in it: they run from SIF images, one per model and major version,
kept per machine and shared by every project.

```bash
chemsampler init my-run && cd my-run      # a project: input/ and runs/, with example inputs
$EDITOR input/*.csv                       # the seeds, the samplers and the annotators
chemsampler fetch                         # the images of every model the inputs name
chemsampler run                           # one round after another, up to 10
```

`init` only creates a new folder; without a name it makes a dummy `chemsampler-test`.
`init my-run --from other-run` starts from another project's input files.

```
my-run/                       ~/.chemsampler/        chemsampler's folder ($CHEMSAMPLER_HOME)
  chemsampler.json              config.json          this machine's settings: cluster profiles
  input/                        sif/                 the images of --local runs, each with a record
  runs/
```

`init` writes the project's two folders to its `chemsampler.json`; the other
commands need only the project. They work anywhere
inside it, or on any project with `-p PATH`. Each run writes a folder under
`runs/`, named by when it started and a short id (`2026-12-21_14-54-46_a3f9c2`),
with an `inputs.json` of the models and the options it ran with, and the tables
described in [What a run does](#what-a-run-does). `inputs.json` also records the image each model ran from: its exact release and sha256. A
project can be copied or moved: `chemsampler.json` names its folders relative
to itself.

Rounds are saved as they finish, with a copy of the inputs. A run stopped in any
way (Ctrl-C, a failed model, a closed terminal, a cancelled job) continues with
`chemsampler resume`: the latest run, or `resume a3f9c2` (its id) for another. Its finished
rounds are read back, not run again, and the round it was in is run again whole. A
finished run goes on with `resume --n-rounds 15` (the rounds in all).

**Where images live.** A run on a cluster reads them from its profile's `sif`
folder, which every project and every user of that folder shares; a `--local` run
from `$CHEMSAMPLER_HOME/sif`. A second project reuses what the first one fetched,
so `fetch` there is instant. Every model runs with `singularity exec --cleanenv`
(Apptainer provides `singularity` too), so nothing of the environment it is
called from reaches it. To move chemsampler's folder, set `CHEMSAMPLER_HOME`
(e.g. `export CHEMSAMPLER_HOME=/shared/.chemsampler` in `~/.bashrc`). A project
made by chemsampler 0.1 (its `chemsampler.json` names `path_to_model_repositories`
and `path_to_envs`) is refused with what to change.

Every model is used at a **major version** (`v1`), given next to it in
`input/*.csv` and required everywhere: models run from Ersilia's SIF images, one
per model and major version (`models-sif` in S3). `chemsampler fetch`
downloads every model the project's `input/*.csv` names; `chemsampler fetch ID@v1
[ID@v1 ...]` (spaces or commas) downloads those instead, from any folder. It says
what is there and what it will download, never changes `input/*.csv`, and is safe to
repeat:

- By default the images are downloaded on the cluster, one job per image, into
  the profile's `sif` folder; with `--local`, into `$CHEMSAMPLER_HOME/sif` here.
- Beside each image, `<image>.json` records what was downloaded (S3's ETag, size,
  sha256) and what is inside (the exact release, e.g. `v1.1.0`; the model's folder
  in the image; whether its output is Fixed or Variable).
- An image already there is not downloaded again. If `models-sif` has rebuilt it
  since, fetch says so; `-f` replaces it. A run that uses the old one keeps it.
- The RDKit annotators (`mw`, `qed`, `tanimoto`) need nothing to fetch: they are
  computed by chemsampler itself, with the RDKit it pins, on the machine that
  drives the run (a cluster run too).

## Inputs

Three files in the project's `input/` folder:

| File | Columns | What it holds |
|---|---|---|
| `seeds.csv` | `smiles` | the starting molecules (seeds), one per row: `s0`, `s1`, ... in order (`run --seed-smiles` gives one instead) |
| `samplers.csv` | `model,version` | the models that propose molecules, at least one: generative models and similarity searches in a library, in any mix |
| `annotators.csv` | `source,model,version,cutoff,direction,priority` | the models or RDKit functions that score molecules |

Exactly one annotator is **primary**, the one optimized; every other one is a
**guard-rail**, which every candidate must satisfy and which needs a cutoff. The
primary's cutoff is optional: a run stops once a molecule meets it, and without one
goes on for all its rounds. Any annotator can be either, including the RDKit ones: `mw`, `qed` and
`tanimoto`, the highest similarity to any seed so far. Every model is checked against a bundled
catalog of what the Hub currently labels for each role, which works offline. The exact
columns, the project file and the catalog are in [docs/inputs.md](docs/inputs.md); how
seeds and pairs are chosen, and the Python API, in [docs/python.md](docs/python.md).

## What a run does

1. **Round 0:** the seeds of `input/seeds.csv` are scored by every annotator.
2. **Round 1:** every seed goes to every sampler, and every molecule they propose is
   scored by every annotator.
3. **Later rounds** run two things side by side:
   - *new seeds:* the best molecules of the whole run that were not seeds yet, each
     with every sampler. They are named on from the inputs (`s2`, `s3`, ...);
   - *repeated pairs:* the earlier seed-sampler pairs that gave the best molecules, run
     again for more. A pair is rated by the mean score of its best molecules.
4. **It stops** when a molecule meets the primary's cutoff, after `--n-rounds`, after
   `--max-stale-rounds` without improvement, or when nothing is left to run.

Only molecules that satisfy every guard-rail become seeds, count for a pair's rating or
can be the best. One that is a seed already (same InChIKey) is dropped, and one already
scored is not scored again. A pair is not repeated when its sampler is a similarity model
(it would give the same), its last run gave nothing new, or none of its molecules
satisfied the guard-rails.

| Option of `run` | Default | What it sets |
|---|---|---|
| `--n-rounds` | 10 | most rounds |
| `--new-seeds` | 5 | new seeds per round, over all inputs |
| `--max-pairs` | 50 | most earlier pairs repeated per round, on top of the new ones |
| `--top-compounds` | 3 | how many of a pair's best molecules rate it |
| `--max-attempts` | 5 | most times a pair is run |
| `--max-stale-rounds` | 3 | rounds in a row without improvement before it stops (0: never) |
| `--tolerance` | 0 | how much a round must beat the best score to count as an improvement |
| `--max-wait` | 60 | minutes to wait for a cluster that cannot be reached (VPN or ssh down) before the run stops |

With 9 samplers and these defaults, a round after the first is up to 95 sampling jobs.

A run writes five kinds of tables, all of them brought up to date after every round:

| File | One row per | What it holds |
|---|---|---|
| `summary.csv` | round | its best molecule, whether that is a new best, and how much the round ran and found |
| `compounds.csv` | molecule | every molecule found, best first: its scores, the first round and the pairs that gave it |
| `seeds.csv` | seed: those of `input/seeds.csv` and every one added later | its score, the round it entered, the seed and sampler it came from, and the input it goes back to |
| `pairs.csv` | attempt of a pair | `done`, `empty` or `failed`, how many molecules it gave, how many were new, its rating |
| `round<n>.csv` | seed and molecule | the round in full (below) |

| Column of `round<n>.csv` | What it holds |
|---|---|
| `smiles` | the molecule |
| `seed` | the seed it was reached from (`s0`) |
| `source` | the sampler that proposed it (`a\|b` if several did) |
| `new` | False if an earlier round had it already |
| one per annotator | its value, empty if it could not be computed |
| `tanimoto` | its highest similarity to any seed so far: the inputs, those of earlier rounds and those of its round |
| `nearest_seed` | the seed that value is about |
| `cutoff_satisfied`, `guardrails_satisfied` | whether it meets the primary's cutoff, and every guard-rail |
| `tanimoto_to_seed` | its similarity to its own `seed`, the one it was generated from |

A molecule that an annotator cannot score stays in the tables with an empty value. A
sampler job that fails is reported and skipped; the run stops if all those of a round
fail, or if an annotator's does. A sampler that proposes nothing is an `empty` line in
`pairs.csv`, and only reported on screen with `run --verbose`.

## Running on a cluster

`chemsampler run` sends a round to a Slurm cluster, one job per seed and model:
the round's seed-sampler pairs, side by side, then, once those are done, every
seed's new candidates with every Hub annotator (`mw`, `qed` and `tanimoto` are computed
here). With `--local`, all of that runs here instead, one after another, which may be
slow. The terminal waits, checking every 10 s (every 60 s once a step passes 5
minutes); one line says how many jobs are waiting, running and done (in a log file,
one every 5 minutes), and each round ends with one on its best molecule. `--verbose`
shows more. If the connection drops, the run waits for the cluster, up to
`--max-wait` minutes. Ctrl-C cancels the run's jobs and keeps the rounds already
finished.

chemsampler, the project and its results stay on your machine: it reaches the
cluster over `ssh`, copying each job's files there and its output back. The
cluster is described once, in `config.json` in chemsampler's folder, never in a
project: `chemsampler config --new` writes one to edit (`ssh`,
`account`, `partition`, `nodes`, and two folders on the cluster: `sif` for the
images, `work` for the jobs' files), then `chemsampler config --check`. Start
long runs inside `tmux`. Every key, and what a run leaves in its folder, are in
[docs/config.md](docs/config.md).

## CLI

| Command | Description |
|---|---|
| `chemsampler init` | Create a project to start an analysis, with its compounds, samplers and annotators (`--from`: copied from another project). |
| `chemsampler config` | Show, create or check the settings for running models, on this machine or on a cluster (HPC): `--check` checks a cluster over ssh (`--job`: with a short job too; `--local`: this machine instead), `--new` writes a first one to edit. |
| `chemsampler fetch` | Download the models an analysis needs, to the cluster (HPC) or to this machine (`--local`). Never edits `input/*.csv`. |
| `chemsampler run` | Search for better compounds than the seeds, round by round, with the project's samplers and annotators. |
| `chemsampler resume` | Continue a stopped run, or give a finished one more rounds; the rounds already done are kept. |
| `chemsampler annotate` | Score your seeds, or any molecule, with the project's annotators; nothing is generated. |
| `chemsampler catalog` | List the models you have downloaded, on the cluster (or `--local`), marking those the project uses and naming those it lacks; or search those the Hub offers (`--hub`). |
| `chemsampler remove` | Delete downloaded models to free space, on the cluster (or `--local`): `remove ID[@v1] ...`, or `--unused` for all this project does not name (another project may). Asks first; your project's files stay as they are. |

```bash
chemsampler fetch                                # everything input/*.csv lists, to the cluster
chemsampler fetch --local                        # the same, to this machine
chemsampler fetch eos9p57@v1,eos4zfy@v1          # these models, no project needed
chemsampler run -p my-run                        # from outside the project, on the default cluster
chemsampler run --seed-smiles "CCO"              # one seed instead of input/seeds.csv
chemsampler run --hpc othercluster              # another profile of config.json
chemsampler run --local                          # every model on this machine (slow)
chemsampler resume                               # continue the latest run where it stopped
chemsampler resume a3f9c2 --n-rounds 15          # let a finished run go on, up to 15 rounds in all
chemsampler annotate                             # score the seeds in input/seeds.csv
chemsampler annotate --smiles "CCO"              # score any molecule
chemsampler annotate --model eos9ei3@v1 --smiles "CCO"   # one model, no project needed
chemsampler catalog                              # the cluster's images: used, release, size
chemsampler catalog --hub malaria                # the Hub's models on a topic, as ID@version
chemsampler catalog --hub --role samplers        # its generators and libraries
chemsampler remove eos9p57 --local               # this machine's image, after asking
chemsampler remove --unused                      # everything input/*.csv does not name
```

(The audit scripts in `examples/gen-models-audit/` have their own `--path-to-models`
flag for their own folder of model clones, unrelated to these commands.) Run
`chemsampler <command> --help` for the full option lists.

## About the Ersilia Open Source Initiative

The [Ersilia Open Source Initiative](https://ersilia.io) is a tech-nonprofit organization fueling sustainable research in the Global South. Ersilia's main asset is the [Ersilia Model Hub](https://github.com/ersilia-os/ersilia), an open-source repository of AI/ML models for antimicrobial drug discovery.

![Ersilia Logo](assets/Ersilia_Brand.png)
