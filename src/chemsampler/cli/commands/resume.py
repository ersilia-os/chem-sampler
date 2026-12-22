import dataclasses
import sys

import click

from ...settings import Settings
from ..create_cli import chemsampler_cli
from ..options import project_option


@chemsampler_cli.command(
    "resume",
    short_help="Continue a stopped run, or give a finished one more rounds; the "
    "rounds already done are kept.",
)
@project_option
@click.option(
    "--n-rounds",
    type=int,
    default=None,
    help="Most rounds in all, those done included.  [default: the run's]",
)
@click.option(
    "--max-stale-rounds",
    type=int,
    default=None,
    help="Rounds in a row without improvement before the run stops; 0 never stops "
    "it.  [default: the run's]",
)
@click.argument("run", required=False)
def resume_cmd(path: str | None, run: str | None, **changes: int | None) -> None:
    """
    Continue a stopped run, or give a finished one more rounds; the rounds already
    done are kept. RUN is its folder or its id (`a3f9c2`); the latest run by default.
    """
    from ... import runs
    from ...config import load_inputs
    from ...project import PROJECT_FILE, Project, locate_project
    from ...utils.logging import logger
    from .run import execute

    changes = {name: value for name, value in changes.items() if value is not None}
    try:
        root = locate_project(path)
        run_dir = runs.find_run(Project.load(root).runs, run)
        record = runs.read_record(run_dir)
        options = record.get("run", {})
        too_old = runs.why_too_old(run_dir, record)
        finished = options.get("status") == "finished"
        if finished and not changes:
            click.secho(f"{run_dir.name} already finished: see {run_dir}", fg="green")
            more = None if too_old else _more(options, runs.progress(run_dir))
            if more:
                name = options.get("id") or run_dir.name
                click.echo(f"To go on with it: `chemsampler resume {name} {more}`")
            return
        if too_old:
            raise ValueError(too_old)
        done = runs.progress(run_dir)
        if changes:
            _check(options, changes, done, finished)
            options.update(changes)
        logger.set_quiet_mode(not options["verbose"])
        options.setdefault("project", root.name)  # runs before run ids
        # the inputs as the run found them, not as the project has them now
        inputs = load_inputs(
            str(root / PROJECT_FILE),
            path_to_input=str(run_dir / runs.INPUT_FOLDER),
        )
    except (ValueError, RuntimeError, FileNotFoundError) as e:
        click.secho(str(e), fg="red")
        sys.exit(1)

    name = options.get("id") or run_dir.name
    opening = f"Resuming {name}: {_where(done.rounds, options['n_rounds'])}."
    execute(inputs, record, run_dir, opening=opening)


def _where(done: int, most: int) -> str:
    """What a run has done, and what comes next."""
    if not done:
        return f"no round done yet, starting with round 1 of {most}"
    rounds = "round 1 done" if done == 1 else f"rounds 1-{done} done"
    if done >= most:
        return f"{rounds}, only its results to write"
    return f"{rounds}, continuing with round {done + 1} of {most}"


def _limits(options: dict, done) -> tuple[bool, bool]:
    """Which of its two limits a run has reached: its rounds, those without improvement."""
    return (
        done.rounds >= options["n_rounds"],
        0 < options["max_stale_rounds"] <= done.stale,
    )


def _more(options: dict, done) -> str:
    """The options that would let a finished run go on; none if nothing would."""
    rounds, stale = _limits(options, done)
    more = [f"--n-rounds {done.rounds + 5}"] if rounds else []
    if stale:
        more.append(f"--max-stale-rounds {done.stale + 3}")
    return " ".join(more)


def _check(options: dict, changes: dict[str, int], done, finished: bool) -> None:
    """Refuse limits a run cannot go on with, before anything starts."""
    numbers = {f.name: options[f.name] for f in dataclasses.fields(Settings)}
    Settings(**{**numbers, **changes})  # out of range
    if finished and not any(_limits(options, done)):
        raise ValueError(
            "the run ended because a compound met the cutoff or nothing was left to "
            "run: more rounds would not change that"
        )
    rounds, stale = _limits({**options, **changes}, done)
    if rounds and (finished or changes.get("n_rounds", done.rounds) < done.rounds):
        raise ValueError(
            f"the run already did {done.rounds} round(s): give an --n-rounds above "
            "that (it counts them all)"
        )
    if stale:
        raise ValueError(
            f"the run already had {done.stale} round(s) in a row without "
            "improvement: give a --max-stale-rounds above that (or 0, to never stop "
            "for it)"
        )
