# Sampling chemical space around a molecule

ChemSampler generates and ranks new candidate molecules around a seed compound, using generative models from the [Ersilia Model Hub](https://ersilia.io/model-hub). It is developed and maintained by the [Ersilia Open Source Initiative](https://ersilia.io).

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
chemsampler init -p my-run && cd my-run   # a project: input/ and runs/, with template inputs
$EDITOR input/*.csv                       # the models, the annotators' cutoffs and the seeds
chemsampler fetch                         # the images of every model the inputs name
chemsampler run                           # one round after another, while it improves
```

`init` only creates a new folder; without `-p` it makes a dummy `chemsampler-test`.

```
my-run/                       ~/.chemsampler/        chemsampler's folder ($CHEMSAMPLER_HOME)
  chemsampler.json              hpc.json             cluster profiles: where each keeps its images
  input/                        sif/                 the images of --local runs, each with a record
  runs/
```

`init` writes the project's two folders to its `chemsampler.json`; the other
commands need only the project. They work anywhere
inside it, or on any project with `-p PATH`. Each run writes a dated folder under
`runs/` with an `inputs.json` of the models and the options it ran with, and one
folder per seed (`seed1/`, `seed2/`, ...: the seeds are climbed one after
another) with its `summary.csv` and one `round<n>.csv` per round. `inputs.json`
also records the image each model ran from: its exact release and sha256. The
paths are absolute: a copied project is refused until its `chemsampler.json`
names its own `input/` and `runs/`.

Rounds are saved as they finish, with a copy of the inputs. A run stopped in any
way (Ctrl-C, a failed model, a closed terminal, a cancelled job) continues with
`chemsampler resume`: the latest run, or `resume RUN` for another. Its finished
rounds are read back, not run again, and the round it was in is run again whole.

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
per model and major version (`models-sif` in S3). `chemsampler fetch ID@v1 [ID@v1
...]` (spaces or commas) tells generators, similarity models and annotators apart
by itself, and needs at least one generator or similarity model. It sets
`input/generators.csv` and `input/similarity.csv` to the ids and their versions,
asking before it changes them (`-f`: without asking); `annotators.csv` stays
yours (its versions are the ones fetched), and fetch says where it disagrees with
the ids. Without ids, it lists every model `input/*.csv` names and fetches them
once you agree. Either way it is safe to repeat:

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

Annotators are required, and so is at least one of similarity and generators.

| Input | File in `input/` | What it holds |
|---|---|---|
| similarity | `similarity.csv` | `model,version`: similarity-search models (one or more), `eos8nyg` (Ersilia Reference Library), `eos1bgt` (COCONUT), `eos80al` (Enamine Hit Locator), `eos3pu0` (Enamine Liquid Stock), `eos9b1c` (Molport) or `eos8698` (Enamine REAL sample) |
| generators | `generators.csv` | `model,version`: generative models |
| annotators | `annotators.csv` | models or RDKit functions that score molecules, each with a cutoff, a direction and a priority |
| seeds | `smiles.csv` | the starting molecules, header `smiles`, one per row; each is climbed in turn (`run --seed-smiles` gives one instead) |

Exactly one annotator is **primary**, the one optimized; every other one is a
**guard-rail**, which every candidate must satisfy. A primary with cutoff `nan` has
none: it is maximised or minimised until a round does not improve. Any annotator can
be either, including the RDKit ones: `mw`, `qed` and
`tanimoto`, the similarity to the seed of each climb (e.g. `rdkit,tanimoto,0.4,higher,guard-rail`
keeps candidates near it). Every model is checked against a bundled catalog of what
the Hub currently labels for each role, which works offline. The exact columns, the
project file and the catalog are in [docs/inputs.md](docs/inputs.md); how a round
picks its winner, and the Python API, in [docs/python.md](docs/python.md).

## Running on a cluster

`chemsampler run` sends every model of a round to a Slurm cluster as its own job
(`--local` runs them here instead: supported, but slow): the similarity and generative models side by side, then, once their
candidates are put together, one job per annotator (`mw`, `qed` and `tanimoto`
included). The terminal waits, checking every 10 s (every 60 s once a step passes
5 minutes), and says how many jobs are pending, running and done; each round is
ranked as a local run would rank it. Ctrl-C cancels the run's jobs and keeps the
rounds already finished.

The cluster is described once, in `hpc.json` in the store, never in a project:
copy [docs/hpc.example.json](docs/hpc.example.json) and edit it. Its `default`
key names the profile used unless a command says `--hpc NAME`.

The project and the store must be on a filesystem the nodes share, at the same
paths (set `CHEMSAMPLER_HOME` there); start long runs inside `tmux`. Or add
`--detach`: the run itself becomes a small job (`env` and `driver` in the
profile), writes what it would print to `run.log` in its folder, and resumes by
itself if the cluster preempts it. Every key, and what a run
leaves in its folder, are in [docs/hpc.md](docs/hpc.md).

## CLI

| Command | Description |
|---|---|
| `chemsampler init` | Create a project for one analysis's inputs and results. |
| `chemsampler fetch` | Download the models' SIF images, on the cluster by default or `--local` (asks first). |
| `chemsampler run` | Generate and score candidate molecules across rounds, saving the result. |
| `chemsampler resume` | Continue a stopped run from the rounds it finished. |
| `chemsampler annotate` | Score a single molecule against a set of annotators (or one model), no generation. |
| `chemsampler catalog` | List the models on this machine; `--hub` lists what the Hub offers, `--update` refreshes the bundled catalog. |
| `chemsampler remove` | Delete models (clone and environment) from the store: `remove ID [ID ...]`, `remove rdkit`, or `--unused` for all the project does not name. Asks first; keeps clones with local work; never edits `input/*.csv`. |
| `chemsampler store` | Show where models, environments and cluster profiles are kept, and how to move them. |

```bash
chemsampler fetch eos9p57@v1,eos8nyg@v1 -f      # set the project's samplers and fetch them
chemsampler fetch --local                        # what input/*.csv lists, into this machine
chemsampler fetch                                # everything input/*.csv lists, after asking
chemsampler run -p my-run                        # from outside the project, on the default cluster
chemsampler run --seed-smiles "CCO"              # one seed instead of input/smiles.csv
chemsampler run --hpc othercluster              # another profile of hpc.json
chemsampler run --local                          # every model on this machine (slow)
chemsampler run --detach                         # the run is a job too
chemsampler resume                               # continue the latest run where it stopped
chemsampler annotate --smiles "CCO"
chemsampler annotate --source rdkit --model mw --smiles "CCO"   # one model, no project needed
chemsampler annotate --source ersilia --model eos9ei3@v1 --smiles "CCO"
chemsampler catalog                              # used / version / cloned / env ready, and why a model is not ready
chemsampler catalog --hub --role generators
chemsampler remove eos9p57                       # clone + environment, after asking
chemsampler remove --unused                      # everything input/*.csv does not name
```

(The audit scripts in `examples/gen-models-audit/` have their own `--path-to-models`
flag for their own folder of model clones, unrelated to these commands.) Run
`chemsampler <command> --help` for the full option lists.

## About the Ersilia Open Source Initiative

The [Ersilia Open Source Initiative](https://ersilia.io) is a tech-nonprofit organization fueling sustainable research in the Global South. Ersilia's main asset is the [Ersilia Model Hub](https://github.com/ersilia-os/ersilia), an open-source repository of AI/ML models for antimicrobial drug discovery.

![Ersilia Logo](assets/Ersilia_Brand.png)
