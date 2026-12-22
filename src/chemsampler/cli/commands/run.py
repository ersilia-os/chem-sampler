import dataclasses
import os
import signal
import sys

import click

from ...settings import Settings
from ..create_cli import chemsampler_cli
from ..options import LOCAL_WARNING, mode_options, project_option, resolve_mode


def _chemsampler_version() -> str:
    import importlib.metadata

    try:
        return importlib.metadata.version("chemsampler")
    except importlib.metadata.PackageNotFoundError:
        return "unknown"


def _stop_on_sigterm(signum, frame):
    # Slurm's preemption and scancel: stop as Ctrl-C does, cancelling the jobs
    raise KeyboardInterrupt


def execute(inputs, record: dict, run_dir, input_dir=None) -> None:
    """
    Run, or continue, the run in `run_dir`, then report and exit as `run` does.

    Every round's table is saved as soon as it is made, and rounds already saved
    are read back instead of run again (see `search`'s `checkpoint`).
    `input_dir` is given for a new run: the folder is made, with a copy of the
    inputs, once the cluster (if any) has been checked.
    """
    import contextlib
    import time

    from ... import execution, runs
    from ...hub.sif import find_images
    from ...search import search, write_result

    options = record["run"]
    hpc = options["hpc"]
    name = options.get("id") or os.path.basename(run_dir)
    start_time = time.time()
    try:
        cluster, job_alive = contextlib.nullcontext(), None
        if hpc is None:
            click.secho(LOCAL_WARNING, fg="yellow")
            images = find_images(
                inputs.versions, execution.LocalExecutor().images(), FETCH_HERE
            )
        else:
            from ...hpc import prepare

            # checks first, submits nothing
            cluster = prepare(hpc, inputs, run_dir, options["project"])
            cluster.max_wait = options.get("max_wait", cluster.max_wait)
            images = cluster.images
            job_alive = cluster.job_alive
            click.echo(f"Running every model on the cluster of profile {hpc!r}.")
        _note_images(record, images)
        if input_dir is not None:
            runs.start(run_dir, input_dir, record)
        runs.take_lock(run_dir, job_alive)
    except (ValueError, RuntimeError, FileNotFoundError) as e:
        click.secho(str(e), fg="red")
        sys.exit(1)
    except KeyboardInterrupt:
        click.secho("\nInterrupted before the first round.", fg="yellow")
        sys.exit(0)

    click.echo(f"Results, saved after every round: {run_dir}")
    runs.set_status(run_dir, record, "running")
    seeds = options["seeds"]
    previous = signal.signal(signal.SIGTERM, _stop_on_sigterm)
    try:
        with cluster as executor, execution.use(executor):
            result = search(
                inputs.samplers,
                inputs.annotators,
                list(seeds.values()),
                settings=Settings(**{k: options[k] for k in SETTINGS}),
                checkpoint=run_dir,
            )
        write_result(result, run_dir)
        elapsed = time.time() - start_time
    except (ValueError, RuntimeError, FileNotFoundError) as e:
        click.secho(str(e), fg="red")
        # a model that failed midway: the rounds before it are still results
        if hasattr(e, "partial"):
            write_result(e.partial, run_dir)
            click.secho(f"Finished rounds written to {run_dir}", fg="yellow")
        runs.set_status(run_dir, record, "failed")
        runs.release_lock(run_dir)
        click.echo(f"Once fixed, continue it with `chemsampler resume {name}`.")
        sys.exit(1)
    except KeyboardInterrupt as e:
        click.secho("\nInterrupted!", fg="yellow")
        if hasattr(e, "partial"):
            write_result(e.partial, run_dir)
            click.secho(f"Partial results written to {run_dir}", fg="yellow")
        runs.set_status(run_dir, record, "stopped")
        runs.release_lock(run_dir)
        click.echo(f"Continue it with `chemsampler resume {name}`.")
        sys.exit(0)
    finally:
        signal.signal(signal.SIGTERM, previous)

    runs.set_status(run_dir, record, "finished")
    runs.release_lock(run_dir)
    if hpc is not None:
        cluster.clean_up()  # the jobs' copies on the cluster; this machine keeps all
    _report(result, elapsed, run_dir)


#: The command that fetches a local run's images.
FETCH_HERE = "chemsampler fetch --local"


def _note_images(record: dict, images: dict) -> None:
    """
    Record which image each Hub model runs from (`inputs.json`), saying so when
    one changed since the run started (`fetch -f` replaced it): rounds from now
    use the new one.
    """
    before = record.get("images", {})
    now = {
        model_id: {k: found[k] for k in ("image", "tag", "sha256")}
        for model_id, found in images.items()
    }
    for model_id, image in now.items():
        old = before.get(model_id)
        if old is not None and old["sha256"] != image["sha256"]:
            click.secho(
                f"{model_id}: its image changed since this run started "
                f"({old['tag']} -> {image['tag']}); the rounds from now use the new one",
                fg="yellow",
            )
    record["images"] = now


def _report(result, elapsed: float, run_dir) -> None:
    if result.best is None:
        click.secho("No compound is better than the inputs.", fg="yellow")
    else:
        best = result.best
        click.secho(
            f"Best compound: {best['smiles']} (score {best['score']:.4g}, round "
            f"{best['round']}, from {best['seed']} by {best['source']}; input "
            f"{best['input']})",
            fg="green",
        )
    click.secho(
        f"The run ended because {result.stopped}, after {elapsed / 60:.1f} min.",
        fg="cyan",
    )
    click.secho(f"Results written to {run_dir}", fg="green")


#: What each of `Settings`' numbers does, for `run --help`, which also shows
#: their defaults.
SETTINGS = {
    "n_rounds": "Most rounds.",
    "new_seeds": (
        "Best compounds so far that become seeds in each round, over all inputs, "
        "and go to every sampler."
    ),
    "max_pairs": (
        "Most earlier seed-sampler pairs run again in a round, on top of the new ones."
    ),
    "top_compounds": "Best compounds of a pair whose mean score rates it.",
    "max_attempts": (
        "Most times a pair is run (always 1 with a similarity model, which gives "
        "the same compounds each time)."
    ),
    "max_seed_tanimoto": (
        "Highest Tanimoto similarity between the new seeds of a round; 1 is no limit."
    ),
    "max_stale_rounds": (
        "Rounds in a row without improvement before the run stops; 0 never stops it."
    ),
    "tolerance": "How much a round must beat the best score to count as an improvement.",
}


def _search_options(command):
    """An option for each of `Settings`' numbers, with its default."""
    for name, text in reversed(SETTINGS.items()):
        default = getattr(Settings, name)
        command = click.option(
            f"--{name.replace('_', '-')}",
            default=default,
            show_default=True,
            type=type(default),
            help=text,
        )(command)
    return command


@chemsampler_cli.command(
    "run",
    short_help="Search for better compounds than the seeds, round by round, with the "
    "project's samplers and annotators.",
)
@project_option
@click.option(
    "--seed-smiles",
    default=None,
    help="One SMILES to start from (default: the seeds in input/seeds.csv).",
)
@_search_options
@mode_options
@click.option(
    "--max-wait",
    default=60,
    show_default=True,
    type=click.IntRange(min=0),
    help="Minutes to wait for a cluster that cannot be reached (VPN or ssh down) "
    "before the run stops; its jobs go on meanwhile.",
)
@click.option(
    "--verbose",
    is_flag=True,
    default=False,
    help="Show every step and model call, with timestamps.",
)
def run_cmd(
    path: str | None,
    seed_smiles: str | None,
    hpc: str | None,
    local: bool,
    max_wait: int,
    verbose: bool,
    **numbers,
) -> None:
    """
    Look for better compounds than the seeds, round by round: each round tries the
    best ones so far with every sampler, and the best seed-sampler pairs again.
    """
    from ...config import load_inputs
    from ...optimize import name_seeds
    from ...project import PROJECT_FILE, Project, locate_project
    from ...utils.logging import logger

    logger.set_quiet_mode(not verbose)

    try:
        settings = Settings(**numbers)
        root = locate_project(path)
        inputs = load_inputs(str(root / PROJECT_FILE))
        hpc = resolve_mode(hpc, local)
    except (ValueError, RuntimeError, FileNotFoundError) as e:
        click.secho(str(e), fg="red")
        sys.exit(1)
    seeds = inputs.seeds
    if seed_smiles is not None:
        from rdkit import Chem

        # RDKit would read "CCO CCN" as CCO, the rest being a name
        spaced = any(c.isspace() for c in seed_smiles.strip())
        if spaced or Chem.MolFromSmiles(seed_smiles) is None:
            click.secho(
                f"--seed-smiles takes one SMILES; RDKit cannot read {seed_smiles!r} "
                "as one (put several seeds in input/seeds.csv)",
                fg="red",
            )
            sys.exit(1)
        if seeds:
            click.secho("--seed-smiles given: ignoring input/seeds.csv", fg="yellow")
        seeds = (seed_smiles,)
    if not seeds:
        click.secho(
            "give a seed: input/seeds.csv (one SMILES per row) or --seed-smiles",
            fg="red",
        )
        sys.exit(1)
    run_dir, input_dir = inputs.new_run_dir(), Project.load(root).input
    # the models it used and how it was launched: enough to run it again
    record = {
        **inputs.describe(),
        "run": {
            "id": run_dir.name.rsplit("_", 1)[-1],
            "project": root.name,  # names its folder on the cluster
            "chemsampler_version": _chemsampler_version(),
            "seeds": name_seeds(seeds),
            **dataclasses.asdict(settings),
            "hpc": hpc,
            "max_wait": max_wait,
            "verbose": verbose,
            "status": "running",
        },
    }
    execute(inputs, record, run_dir, input_dir)
