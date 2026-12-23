# How a run chooses, and the Python API

Samplers (generators and similarity models) propose molecules, and annotators
score them. `search` alternates the two, round by round. Exactly one annotator is
**primary** (optimized); every other one is a **guard-rail** (a molecule that does
not satisfy it never becomes a seed and is never the best). A lighter
`annotate(smiles, annotators, seeds)` scores one or several molecules with no sampling
or rounds, which is handy for checking the seeds' baseline.

## What happens in a round

1. **Sampling.** The round's seed-sampler pairs run. In round 1 these are all the inputs
   with all the samplers.
2. **Scoring.** Molecules that are any of the seeds (same InChIKey) are dropped, those
   already scored keep their values, and the rest go to every annotator. A value that
   cannot be computed is left empty; broken molecules (radicals, fragments) are scored
   like any other.
3. **Rating.** Each pair is rated by the mean primary score of its best `top_compounds`
   molecules that satisfy every guard-rail, over all its attempts (of those there are,
   if fewer).
4. **Stopping**, see below.
5. **Choosing the next round.**
   - *New seeds:* the best `new_seeds` molecules of the whole run that satisfy the
     guard-rails and were never a seed, whichever input they come from. A `tanimoto`
     guard-rail is checked again here, against all the seeds so far and those just
     chosen. Each goes to every sampler.
   - *Pairs to repeat:* the `max_pairs` best-rated of all the earlier pairs. All of them
     compete by the scores they reached, so a good pair of an early round gives way to
     better ones found later.

A pair is **not** repeated when its sampler is a similarity model, it has had its
`max_attempts`, its last attempt gave nothing it had not given before, or it has no
rating (it gave nothing, nothing satisfied the guard-rails, or its first job failed).

## When it stops

At the end of a round, when:

- a molecule that satisfies the guard-rails meets the primary's cutoff (reaching it is
  enough; an input that meets it does not count). Without a cutoff (empty in the CSV,
  `nan` in Python), or with an infinite one, this never happens;
- it was round `n_rounds`;
- `max_stale_rounds` rounds in a row did not beat the best score by more than
  `tolerance`. The score to beat starts as that of the best input that satisfies the
  guard-rails; if none does, any molecule that does is an improvement;
- there is no new seed and no pair to repeat.

## From Python

```python
from chemsampler.config import load_inputs
from chemsampler.search import search, write_result
from chemsampler.settings import Settings

# run from inside a project: its inputs, its seeds (input/seeds.csv) and the
# store's models are found for you
inputs = load_inputs()
result = search(
    inputs.samplers,
    inputs.annotators,
    inputs.seeds,
    settings=Settings(n_rounds=3, new_seeds=3, max_pairs=10),
)
result.best        # the best molecule, or None if none beats the inputs
result.compounds   # every molecule found, best first
write_result(result, "somewhere")
```

`Settings` holds the numbers above, with the defaults of `chemsampler run`. `result` has
the tables a run writes (see the README): `summary`, `compounds`, `seeds`, `pairs` and
`rounds[n]`, and `stopped`, why it ended. Seeds are one SMILES or a list, named `s0`,
`s1`, ... in order.

To limit similarity to the seeds, add a Tanimoto annotator, e.g.
`AnnotatorSpec("tanimoto", TanimotoAnnotator(), 0.8, "lower", priority="guard-rail")`
(from `chemsampler.models.annotator`); `search` compares molecules with all
the seeds so far and takes the highest value. RDKit annotators are computed with
chemsampler's own RDKit, in this process.

`search` takes one sampler or a list, e.g.
`[HubSampler("eos9p57", "v1"), HubSampler("eos1bgt", "v1")]` (from
`chemsampler.models.sampler`). `load_inputs` refuses a model the catalog does not
know or labels for another role; samplers built by hand are not checked.
