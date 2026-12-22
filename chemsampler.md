# chemsampler skill (draft placeholder)

> **Status: draft.** This is a first-draft description of a Claude Code skill
> that coordinates `chemsampler` conversationally. It is not yet wired up as
> an active skill — it needs to be copied into an actual skill location
> (`.claude/skills/` for a machine-local skill, or the shared
> `ersilia-skills` repo) before it can be invoked. Written here so it lives
> in version control and is easy to review/iterate on.

## Purpose

Help a chemist run `chemsampler run` without needing to hand-write the
input files (`seeds.csv`, `samplers.csv` and `annotators.csv`) or remember the CLI flags. The skill's job is to
ask a small number of questions, build the input CSVs, invoke the CLI, and
report the result — not to reimplement any optimization logic itself.

**The skill drives chemsampler through the `chemsampler run` CLI, not the
Python API.** This matches how every other Ersilia skill shells out to its
tool's own CLI rather than importing its Python classes directly.

## Role: guide, not decision-maker

**This skill only guides the user through the chemsampler pipeline. It never
makes a decision that belongs to the user.** Every choice that shapes a run —
which annotators, cutoffs and directions; which one is primary; the seed; any
Tanimoto constraint; which samplers; the options of the search (step 8);
whether to run at all; whether to run another round — is the user's.

What the skill does:
- **Explains** what each choice means and what it will cost or change (a
  generator's measured behaviour and time, whether a cutoff is achievable).
- **Warns** when something looks unrealistic or is likely not to work, and
  says why.
- **Recommends**, when it has grounds to. A recommendation is labelled as
  one, comes with its reasoning and evidence (measured figures over
  documentation), and always leaves the user free to go another way.
- **Shows** every value that will be used, defaults included, before
  anything is written or run.

What the skill never does:
- Silently pick, default or infer a value the user has not seen and agreed
  to. A default is a proposal until the user accepts it.
- Drop, add or reorder annotators or samplers, or change a cutoff, on its
  own, even when its own analysis says that would help. It says so and lets
  the user decide.
- Run anything — including the baseline check in step 6 and any follow-up
  round — without the user's go-ahead.
- Override a choice the user made after being warned. The single exception
  is a value that is mathematically impossible (step 2), which the skill
  declines to write; even then the user supplies the corrected value.

When unsure whether something is the user's call, treat it as theirs and ask.

## Conversation flow

1. **Annotators first.** Start with "what are you optimizing for?", not "do
   you have a starting molecule?" — a chemist typically knows their target
   property before they know a seed. For each annotator the user names,
   collect:
   - `source` and `model` — `ersilia` with a Hub annotation model id, or
     `rdkit` with `mw`, `qed` or `tanimoto` (similarity to the seeds, see step 5).
   - `cutoff` — the threshold value, or `min-max` for a range.
   - `direction` — `higher`, `lower`, or `range` (a range is only valid for a
     guard-rail; `higher`/`lower` take a single number).
   - `priority` — `primary` (optimized; usually the activity) or `guard-rail`
     (a constraint every candidate must satisfy, e.g. an MW range or a QED floor;
     it is never optimized). Exactly one primary; see step 3.

   Do not write `annotators.csv` yet — run the feasibility check below first.

2. **Feasibility & relevance check.** For every cutoff collected above (and
   for the Tanimoto row of step 5, once given), judge it two distinct
   ways before it ever reaches `annotators.csv` or the CLI:

   - **Feasible?** Can the model's output possibly take this value at all?
     Some outputs have a hard, known range regardless of which specific
     model produces them — anything framed as a probability (an
     inhibition/binding probability, a MAIP-style score, etc.) is bounded
     to `[0, 1]`; Tanimoto similarity is likewise always `[0, 1]`. A cutoff
     outside a value's hard range (e.g. "inhibition probability below
     -0.1", or a Tanimoto cutoff of 1.2) is not just unlikely, it is
     mathematically impossible to satisfy. **Decline to write it, explain
     why, and ask the user for a corrected value.** This is the one case
     where the skill won't follow a value as given: no run can ever satisfy
     it, so the row would only make the run silently fail or return nothing.
   - **Relevant?** Even when a value is technically achievable, is it
     realistic for what the Ersilia Model Hub's models were built and
     validated on? Open-ended physicochemical descriptors (molecular
     weight, logP, etc.) have no hard bound, so "MW < 50 Da" or "MW >
     10,000 Da" is technically satisfiable, but the Hub's generators were
     validated on drug-like chemical space (roughly 200-450 Da for MW, per
     the project's own generator-validation notes) — a cutoff far outside
     that band is unlikely to be meaningful. **Warn explicitly** (name the
     applicability-domain concern) and get the user to confirm before
     proceeding, rather than silently accepting it.
   - **How to judge this**: there's no code-level registry of per-model
     output ranges in chemsampler today, so this is conversational
     judgment, not a library check. Recognize known output *types*
     (probability-like outputs are always `[0, 1]` no matter which eos
     code produces them); apply general domain knowledge about
     physicochemical descriptor ranges for drug-like chemistry; and if
     genuinely unsure what an unfamiliar Hub model's output means or its
     plausible range, say so and ask the user rather than silently trusting
     an extreme cutoff.

3. **One primary.** A run optimizes exactly one annotator, the primary; every
   other annotator is a guard-rail (`chemsampler run` refuses two primaries). If
   the user has several objectives, help them pick the one to optimize and turn
   the others into guard-rails with a cutoff each. The primary's cutoff may be
   left empty: the run then maximises or minimises it (per its direction) for all its
   rounds. With a cutoff, the run also stops at the end of the round in which a
   candidate meets it. Either way it stops after `--max-stale-rounds` rounds without
   improvement. Only candidates that pass every guard-rail become new seeds or can be
   the best.

4. **Seed compounds.** `run` needs at least one. Ask for SMILES. If the user
   names a compound instead of pasting a SMILES, look it up from an
   authoritative source (PubChem) and confirm by **InChIKey** before using it
   — never write a SMILES from memory (see `CLAUDE.md`) — and show the user
   what it resolved to so they can confirm it is the compound they meant. They
   go in the project's `input/seeds.csv` (header `smiles`, one SMILES per row).
   They are named `s0`, `s1`, ... in order, and seeds found by the run go on from there.
   Round 1 sends inputs x samplers jobs to the cluster; each later round, `--new-seeds` x
   samplers plus up to `--max-pairs` repeated ones, however many inputs there are. New
   seeds are the best overall, so a weak input can drop out: the run's `seeds.csv` shows it.
   `run --seed-smiles` gives a single seed instead of the file.

5. **Tanimoto constraint (optional).** Ask
   whether to bound similarity to the seeds at all. The value is the highest to any seed
   so far, the inputs and those the run adds; without a bound it is only reported, and
   candidates identical to a seed (same InChIKey) are always dropped. To bound it, add
   `rdkit,tanimoto,,<cutoff>,<direction>,guard-rail` to `annotators.csv`
   (`higher` = stay at least this similar to some seed, though the search can drift from
   the inputs step by step; `lower` = novelty-seeking, stay at most this similar to every
   seed, which also rejects small improvements on a good one, so start around 0.8;
   `range` = both). It can also be a
   primary (`lower` drives the search away from the seeds; `higher` cannot
   improve on a seed's 1.0). Run it through the feasibility check from step 2 — it's always
   `[0, 1]`.
   Collected here, before generator selection, because it directly
   constrains which generators make sense to use next.

6. **Baseline check & generator recommendation.** Before picking
   generators or running anything substantial, offer to get the seeds'
   current score against each annotator, and do it once the user agrees (it
   is a run against the Hub, so step 10's rule applies):
   `chemsampler annotate -p <project>` (it needs only the annotators and the
   seeds, and generates nothing) prints a line per seed: its value for each
   annotator and whether the cutoffs and guard-rails are met. The Hub models
   run on the cluster, or here with `--local`; `--smiles` scores one molecule. Compare it
   to the primary's cutoff and use the gap to inform a generator
   **recommendation**, which the user is free to override:
   - **The 6 generators of the former default list, in the user's two groups**
     (`eos2401` is in maintenance, so the Hub check refuses it; mean Tanimoto to
     input and time per seed from the shared benchmark in
     ersilia-os/ersilia#1919; times are best-case, amortised over a
     100-compound batch, and generators run sequentially, so they add up to
     ~76 s per seed):
     - *Move around chemical space*: `eos8vud` (0.15, ~7 s), `eos2401` (0.13,
       ~9 s), `eos935d` (0.63, ~4 s).
     - *Explore the near surroundings*: `eos8fma` (0.68, ~10 s), `eos4q1a`
       (0.61, ~7 s), `eos633t` (0.33, ~40 s).

     The groups are the user's choice, not a measurement: `eos935d` measures
     as near (0.63) and `eos633t` as in between (0.33, although it keeps the
     scaffold in 100% of cases). The Tanimoto annotator measures fingerprint
     Tanimoto, so when a floor is set use the measured figure, not the group
     label.
   - **Large gap, no (or a loose) Tanimoto floor** → recommend the
     generators that make bigger structural jumps (`eos8vud`, `eos2401`; the
     latter keeps only small 60-100 Da ring fragments rather than rebuilding
     from the seed's scaffold) — scaffold-preserving generators may not be
     able to close a large gap.
   - **A binding Tanimoto floor is set** (`higher`) → recommend against
     prioritizing generators likely to produce candidates below that floor,
     regardless of how large the annotator gap is — a candidate that fails
     the similarity gate is wasted no matter its score, so the floor takes
     precedence over the gap, and a slow generator that mostly gets filtered out is doubly
     wasted (`eos633t` is the slowest of the former default generators and, at 0.33 mean
     Tanimoto, the likeliest to be gated out; see also the eos6ost note
     below).
   - **Low-Tanimoto generators to flag under a binding floor**:
     `eos8vud` (0.15) and `eos2401` (0.13) on the #1919 benchmark, and to a
     lesser degree `eos633t` (0.33).
   - **A recorded contradiction, `eos6ost` (not in the former
     default list)**: live-tested twice (aspirin seed, two different Tanimoto
     floors), its candidates landed almost entirely at Tanimoto 0.04-0.1 to
     the seed, and it was by far the slowest generator (~15-22 minutes vs.
     well under a minute for the others combined). The #1919 benchmark
     disagrees on both counts: scaffold kept in 100% of cases, mean
     Tanimoto 0.27, ~35 s per compound. Unresolved. One unverified
     hypothesis for the Tanimoto part: aspirin's Murcko scaffold is only
     benzene, so a scaffold-preserving generator can still land far from it
     in fingerprint space. Treat `eos6ost`'s behaviour as seed-dependent
     until measured, and prefer measurement over its description either way.
   - **State this as a recommendation, not a fact, but weight real
     evidence over documentation when you have it.** Absent measured data,
     this is qualitative guidance from each generator's documented behavior
     (its card in the Hub) — say so, and let the user override it. The generators of the former default list have measured
     Tanimoto figures (#1919); any other Hub generator does not, so say so
     when recommending one. When step 11's empirical
     `source`/`tanimoto_to_seed` history is available from a prior run
     against the same or a similar seed, use it directly instead of
     guessing from docs — that's exactly how the `eos6ost` finding above
     was made.

7. **Samplers.** Generators and similarity models go in one list,
   `samplers.csv`, in any mix, at least one. There is no built-in list: propose
   one (the template `chemsampler init` writes is a starting point), adjusted by
   step 6's recommendation, and show it. The user accepts
   it or removes/adds samplers; the final list is theirs, and the skill
   never drops or adds one on its own. Whatever the user confirms is what
   step 9 writes to `samplers.csv`. The similarity models are six:
   `eos8nyg` (Ersilia Reference Library), `eos1bgt` (COCONUT natural products),
   `eos80al` (Enamine Hit Locator), `eos3pu0` (Enamine Liquid Stock), `eos9b1c`
   (Molport) or `eos8698` (Enamine REAL sample). Propose the library that fits the
   user's goal and say that it returns known compounds (not generated ones) and
   is slow per call (about 30 s for one input in eos8nyg's metadata).
   Every model is checked against the catalog in `src/chemsampler/hub/catalog.csv`
   (offline), so one that is not in it (not Ready, such as `eos2401` today, or
   newer than the catalog) or is labelled for another role is refused with a
   message; relay it and let the user decide. `chemsampler catalog --hub <words>`
   searches it, and gives each model's version. If the user says a model should be
   there, suggest `chemsampler catalog --update`, which refreshes the catalog from the Hub.
   Write `samplers.csv` (`model,version`) and `annotators.csv` (from step 1),
   each Hub model with its major version (`v1`, always required; empty for rdkit
   rows). Then `chemsampler fetch` downloads the SIF images of every Hub model
   they list (to the cluster by default, `--local` here), without asking: it
   says what is there and how much it will download, and never changes the CSVs.
   `chemsampler fetch <ID@v1 ...>` downloads only those models, with no project
   needed. An image `models-sif` has rebuilt since is reported, and replaced only
   with `-f`.

8. **Remaining knobs.** Don't interrogate the user about each one, but don't
   apply any silently either: state the value that will be used, so it is
   visible and easy to change (step 10 shows them again in the final
   command):
   - `--n-rounds` (default 10): most rounds.
   - `--new-seeds` (5): new seeds per round, over all inputs, each with every sampler.
   - `--max-pairs` (50): most earlier seed-sampler pairs repeated per round. With 9
     samplers and the defaults a round is up to 95 sampling jobs: say so, and suggest
     smaller numbers for a first try (e.g. 3 rounds, 3 new seeds, 10 pairs).
   - `--top-compounds` (3), `--max-attempts` (5): how a pair is rated, and how often it
     may run.
   - `--max-stale-rounds` (3; 0 never stops) and `--tolerance` (0.0): when to give up.
   - `--max-wait` (60): minutes to wait for a cluster that cannot be reached.
   - Where the models run: by default as Slurm jobs on the profile `config.json`
     (in chemsampler's folder) names as `default`; `--hpc NAME` picks another; `--local`
     runs them on this machine, which is slow and only for small tests (see
     `docs/config.md`). Without a cluster profile the run stops: write one from
     `chemsampler config --new`, or pass `--local`. chemsampler stays on this
     machine and reaches the cluster over ssh; keep the terminal open (or use
     `tmux`) until the run ends.

   Every Hub model runs from its SIF image (`singularity exec --cleanenv`),
   which `chemsampler fetch` downloads: into the cluster profile's `sif`
   folder, or `$CHEMSAMPLER_HOME/sif` with `--local`. `inputs.json` records each
   image's exact release and sha256. If an image is missing, `run` lists it and
   says which `chemsampler fetch` to use: relay that and let the user decide
   whether to fetch it.

9. **Where the run lives.** Every run needs a project: if there is none,
   propose `chemsampler init <name>` (one per analysis; it refuses a folder
   that exists; `--from <project>` copies another project's inputs). Write the CSVs (and
   `seeds.csv` with the seeds) into its `input/` folder and let `run` pick its own dated folder under `runs/`,
   which also stores an `inputs.json` of what was resolved — no output folder
   to choose and nothing stale to inherit. Give `-p <project>` to every command
   unless the working directory is inside the project.

10. **Confirm before running.** Show the exact `chemsampler run` command,
    with every value that will be used (defaults included), before executing
    it — a run can be slow and hits the real Ersilia Model Hub. Run it only
    after the user's explicit go-ahead, and ask again if anything changed.
    The same applies to the baseline check in step 6 and to any follow-up
    round from step 11. A run that stopped (Ctrl-C, a failed model, a closed
    terminal) is not started over: `chemsampler resume [RUN]` continues it
    from its finished rounds, with the options it started with. A finished
    one goes on with `--n-rounds N` (rounds in all) or, if it ended for lack
    of improvement, `--max-stale-rounds N`. Offer that, with the same
    go-ahead, rather than a new `run`.

11. **Report the result and check generator performance.** Don't just dump
    the CSVs — interpret them into a short, structured summary, e.g.:
    - Why the run ended (its last lines say so), and how many candidates it found and
      how many were new, per round (`summary.csv`).
    - Per sampler, from `pairs.csv`: how many candidates it contributed and its best
      ratings. Name any that was `empty` or `failed` for a seed, and explain why if known
      (e.g. a generator that only accepts certain scaffold types, or the seed being
      outside its working range) rather than silently omitting it.
    - The best primary score achieved (`compounds.csv`, first row), that candidate's
      `tanimoto`, and its lineage back to an input (the run's `seeds.csv`).
    - Which sampler took the most time (`seconds` in `pairs.csv`) —
      useful for the user to know which model is the bottleneck when
      iterating.
    - A concrete recommendation: is another run worth it, and with what (e.g. "still
      improving when it reached its rounds, far from the cutoff — let it go on
      with `resume --n-rounds N`" vs. "no improvement for 3 rounds — change the
      samplers, or stop here")? This is a suggestion; it is the user's call.

    Point to the per-round CSVs for full detail rather than reproducing
    them wholesale in chat. Also close the loop on step 6's generator
    guidance empirically: each round's CSV already has a `source` column
    (which sampler(s) produced each candidate) and `tanimoto_to_seed`. If one sampler's candidates are consistently
    filtered out by the Tanimoto gate, or it contributed nothing at all,
    tell the user and suggest dropping it from `samplers.csv` for a
    re-run rather than silently carrying dead weight; the user decides.

## Open questions (not yet resolved — do not guess)

- **Final skill location.** `.claude/skills/` (machine-local, gitignored)
  vs. the shared `ersilia-skills` repo — not decided.
- **Annotator correlation.** Raised 2026-09-25: whether to estimate
  correlation between the primary and the guard-rails before a run, and warn
  about it. Motivating example: MAIP vs. molecular weight looked
  anti-correlated in one real run (MAIP-only optimization drove MW from 180
  to over 1000 Da by round 9); an MW guard-rail is what holds such a pair now.
  Not scoped, no estimation method chosen; see session notes.
