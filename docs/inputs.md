# Inputs

A run needs three CSV files, in the project's `input/` folder. `chemsampler init`
writes an example of each, or with `--from PROJECT` copies another project's:

- **Seed:** ibuprofen.
- **Samplers:** `eos3pu0`, similar compounds in Enamine's liquid stock, and `eos633t`,
  a scaffold-based generator (MoLeR).
- **Primary:** `eos4zfy` (MAIP), a score of antimalarial potential: higher is better,
  with no cutoff.
- **Guard-rails:** molecular weight (`mw`) from 200 to 600, and drug-likeness (`qed`) of
  at least 0.4.

| File | Header | Rules |
|---|---|---|
| `seeds.csv` | `smiles` | one SMILES per row, at least one (or `run --seed-smiles`) |
| `samplers.csv` | `model,version` | at least one Hub model |
| `annotators.csv` | `source,model,version,cutoff,direction,priority` (+ `column`) | exactly one `primary`; every other row is a `guard-rail` |

Earlier versions had `smiles.csv` or `input.csv` (now `seeds.csv`), and `generators.csv` and
`similarity.csv` (now both in `samplers.csv`). A folder that still has one of them
is refused: rename it, or move its rows to the new file and delete it.

`version` is the model's major version, e.g. `v1`: models run from Ersilia's
SIF images, one per model and major version, and the exact release inside
(e.g. `v1.1.0`) is recorded when the image is fetched. A Hub model needs one: an
empty cell, `live` or a full tag such as `v1.0.0` is an error. An `rdkit`
annotator has none (leave the cell empty). In a config file the lists are objects:
`"samplers": [{"model": "eos9p57", "version": "v1"}]`, and an annotator
object takes a `version` key.

## Seeds

`run` needs a seed: the molecules in `seeds.csv`, or the one SMILES of
`--seed-smiles`, which overrides the file (with a note). They are named `s0`, `s1`,
`s2`, ... in the file's order, and those ids are in every table, in `inputs.json` and
in the jobs' names. Every seed is tried with every sampler, on its own: they share
the rounds, not their candidates. A seed the primary cannot score is reported and
left out after round 0. A SMILES
RDKit cannot read, one with a space in it (RDKit would read the rest as a
name), or the same molecule twice (the same InChIKey, however it is written) is refused.
`init` writes one with ibuprofen.

No candidate is ever one of the seeds: one with the InChIKey of any seed is dropped
before it is scored. The InChIKey tells stereoisomers and salts apart, so those of a
seed are candidates like any other.

## Samplers

A sampler takes one molecule and proposes others. There are two kinds, and a list
can mix them; the catalog knows which is which:

- **Generators** (Sampling / Generation in the Hub) make new molecules.
- **Similarity models** (Sampling / Similarity search) return the molecule's
  nearest neighbours in a library: known compounds. Six are accepted: `eos8nyg`
  (Ersilia Reference Library), `eos1bgt` (COCONUT natural products), `eos80al`
  (Enamine Hit Locator), `eos3pu0` (Enamine Liquid Stock), `eos9b1c` (Molport) and
  `eos8698` (Enamine REAL sample); the Hub's others call outside services.

In each round every sampler works on every new seed, and the generators that did best
are run again on theirs (a similarity model would return the same); the `source` column
says which sampler proposed each molecule.
`chemsampler catalog --hub --role samplers` lists them all with their kind, and
`chemsampler fetch ID@v1 [ID@v1 ...]` sets `samplers.csv` to the samplers it is
given (`annotators.csv` is always yours to write).

## Annotators

`source` is `ersilia` (`model` is a Hub id) or `rdkit` (`model` is `mw`, `qed` or
`tanimoto`). `cutoff` is a number, or `min-max` with `direction` `range`
(`higher`/`lower` take a single number, and only a guard-rail can be a range).
Only the primary can leave it empty: a run stops once a molecule meets the primary's
cutoff, and without one goes on for all its rounds. `priority` is `primary` (optimized;
exactly one) or `guard-rail` (a constraint every new seed must satisfy).

`tanimoto` is each candidate's highest similarity to any seed of `seeds.csv` (Morgan
fingerprints, radius 2, 2048 bits; a seed itself scores 1.0), and `nearest_seed` in
the tables says which seed that is. The similarity to the candidate's own seed is
always there too, as `tanimoto_to_seed`.
As a guard-rail, `1,lower` accepts any similarity and only reports
it. A lower cutoff (`0.8,lower`) keeps candidates away from all of them; `higher` and
`range` work too. As a primary, `lower` pushes the search away from the seeds. `mw`, `qed` and `tanimoto` are computed by chemsampler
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
