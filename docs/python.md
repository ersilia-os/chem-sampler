# How a run works, and the Python API

Samplers (generators and similarity models) propose molecules, and annotators
score them. `hill_climb` alternates the two for every seed, promoting each seed's
best candidate of a round to start its next one. Exactly one annotator is
**primary** (optimized); every other one is a **guard-rail** (a candidate that does
not satisfy it never wins). A lighter
`annotate(smiles, annotators, seeds)` scores one molecule with no sampling or
rounds, which is handy for checking a seed's baseline.

## How a round picks its winners

For each seed, among its own candidates:

1. Candidates that are one of the seeds (same InChIKey) are dropped. Every other one is
   scored by every annotator. A value that cannot be computed is left empty; broken
   molecules (radicals, fragments) are scored like any other.
2. Candidates that fail any guard-rail are set aside; they can never win.
3. Among the rest, the best primary value wins: the highest for `higher`, the
   lowest for `lower`. A candidate with an empty value never wins.
4. The winner becomes the seed's new best, and what its next round starts from, if
   it beats the current best by more than `tolerance`.

A seed stops when a round does not improve it, when no candidate passes the
guard-rails (the best stays the previous round's, or the seed), when the primary's
cutoff is met, or after `n_rounds`; the others go on. A primary without a cutoff
(empty in the CSV, `nan` in Python) is optimized until a round does not improve or
the rounds run out. An infinite cutoff never stops a seed early either.

## From Python

```python
from chemsampler.config import load_inputs
from chemsampler.optimize import hill_climb

# run from inside a project: its inputs, its seeds (input/input.csv) and the
# store's models are found for you
inputs = load_inputs()
summary, candidates_by_round = hill_climb(
    inputs.samplers,
    inputs.annotators,
    inputs.seeds,
)
```

`summary` has one row per round and seed (`round`, `seed`, `smiles`, `score`,
`is_new_best`). `candidates_by_round[n]` is round `n`'s table, as in its
`round<n>.csv` (see the README): one row per seed and candidate, seed by seed, best
first. Seeds are one SMILES or a list, named `s0`, `s1`, ... in order.

To limit similarity to the seeds, add a Tanimoto annotator, e.g.
`AnnotatorSpec("tanimoto", TanimotoAnnotator(), 0.4, "higher", priority="guard-rail")`
(from `chemsampler.models.annotator`); `hill_climb` compares candidates with all the
seeds and takes the highest value. `"lower"` pushes toward novelty instead. RDKit
annotators are computed with chemsampler's own RDKit, in this process.

`hill_climb` takes one sampler or a list, e.g.
`[HubSampler("eos9p57", "v1"), HubSampler("eos1bgt", "v1")]` (from
`chemsampler.models.sampler`). `load_inputs` refuses a model the catalog does not
know or labels for another role; samplers built by hand are not checked.
