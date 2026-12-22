# Inputs

A run needs three CSV files, in the project's `input/` folder. `chemsampler init`
writes a template of each: ibuprofen as the seed, one generator and one
similarity model as samplers, and a Hub annotator with RDKit guard-rails.

| File | Header | Rules |
|---|---|---|
| `input.csv` | `smiles` | one SMILES per row, at least one (or `run --seed-smiles`) |
| `samplers.csv` | `model,version` | at least one Hub model |
| `annotators.csv` | `source,model,version,cutoff,direction,priority` (+ `column`) | exactly one `primary`; every other row is a `guard-rail` |

Earlier versions had `smiles.csv` (now `input.csv`), and `generators.csv` and
`similarity.csv` (now both in `samplers.csv`). A folder that still has one of them
is refused: move its rows to the new file and delete it.

`version` is the model's major version, e.g. `v1`: models run from Ersilia's
SIF images, one per model and major version, and the exact release inside
(e.g. `v1.1.0`) is recorded when the image is fetched. A Hub model needs one: an
empty cell, `live` or a full tag such as `v1.0.0` is an error. An `rdkit`
annotator has none (leave the cell empty). In a config file the lists are objects:
`"samplers": [{"model": "eos9p57", "version": "v1"}]`, and an annotator
object takes a `version` key.

## Seeds

`run` needs a seed: the molecules in `input.csv`, or the one SMILES of
`--seed-smiles`, which overrides the file (with a note). Each seed is climbed in
turn, as if it were a run of its own, in its own folder of the run: `seed1/`,
`seed2/`, ... (zero-padded from 10 seeds on), each with its `round<n>.csv`,
`summary.csv` and, on a cluster, its `jobs/` and `jobs.json`. A stopped run
resumes in the seed it was in; the seeds before it are only read back. A SMILES
RDKit cannot read, one with a space in it (RDKit would read the rest as a
name), or the same molecule twice is refused. `init` writes one with ibuprofen.

## Samplers

A sampler takes one molecule and proposes others. There are two kinds, and a list
can mix them; the catalog knows which is which:

- **Generators** (Sampling / Generation in the Hub) make new molecules.
- **Similarity models** (Sampling / Similarity search) return the molecule's
  nearest neighbours in a library: known compounds. Six are accepted: `eos8nyg`
  (Ersilia Reference Library), `eos1bgt` (COCONUT natural products), `eos80al`
  (Enamine Hit Locator), `eos3pu0` (Enamine Liquid Stock), `eos9b1c` (Molport) and
  `eos8698` (Enamine REAL sample); the Hub's others call outside services.

In each round every sampler works on the current best molecule, and their
candidates are put together; the `source` column says which sampler proposed each.
`chemsampler catalog --hub --role samplers` lists them all with their kind, and
`chemsampler fetch ID@v1 [ID@v1 ...]` sets `samplers.csv` to the samplers it is
given (`annotators.csv` is always yours to write).

## Annotators

`source` is `ersilia` (`model` is a Hub id) or `rdkit` (`model` is `mw`, `qed` or
`tanimoto`). `cutoff` is a number, or `min-max` with `direction` `range`
(`higher`/`lower` take a single number, and only a guard-rail can be a range).
Only the primary can leave it empty: it then has no cutoff and is simply optimized.
`priority` is `primary` (optimized; exactly one) or `guard-rail` (a constraint every
winner must satisfy).

`tanimoto` is the similarity of each candidate to the seed of its climb (Morgan
fingerprints, radius 2, 2048 bits; the seed itself scores 1.0).
As a guard-rail it keeps candidates near the seed (`0.4,higher`), away from it
(`0.6,lower`) or both (`0.4-0.9,range`); as a primary, `lower` pushes the search
away from the seed. `mw`, `qed` and `tanimoto` are computed by chemsampler
itself, with the RDKit it pins, on the machine that drives the run, also for a
cluster run: nothing to fetch, and the same values everywhere. `column` (a multi-output Hub model) is optional.

## The project file

`chemsampler init` writes the project's two folders into its `chemsampler.json`,
relative to the project folder, so a project can be copied or moved:

```json
{
  "path_to_input": "input",
  "path_to_runs": "runs"
}
```

`path_to_input` is the folder with the input CSVs, `path_to_runs` where each run
writes its dated folder. To change one later, edit the file (an absolute path also
works; one that points into another project is refused). The models' images are not the project's:
see the README. A file of chemsampler 0.1 that also names
`path_to_model_repositories` and `path_to_envs` is refused: delete those two keys
and give each Hub model in `input/*.csv` its major version.

## The catalog

Every Hub model is checked against
[`src/chemsampler/hub/catalog.csv`](../src/chemsampler/hub/catalog.csv): samplers
must be labelled Sampling (Generation, or Similarity search for the six above),
annotators Annotation. The catalog lists only models the Hub lists (the Ready
ones). The check is instant and works offline.

`chemsampler catalog --update` rebuilds the catalog from the Hub (about 20 s, needs
a network connection), tells you which models are new or gone, and leaves the file
untouched if the Hub cannot be reached. Commit the file after running it.
