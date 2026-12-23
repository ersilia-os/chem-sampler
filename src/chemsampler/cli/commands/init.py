import os
import shlex
import shutil
import sys
from pathlib import Path

import click

from ..create_cli import chemsampler_cli

#: The folder made when `--path` is not given: a dummy project to try things in.
DEFAULT_NAME = "chemsampler-test"


def _folder_to_enter(root: Path) -> str:
    """`root` as one would type it after `cd`: relative when it is under here."""
    try:
        return shlex.quote(str(root.relative_to(Path.cwd())))
    except ValueError:
        return shlex.quote(str(root))


@chemsampler_cli.command(
    "init",
    short_help="Create a project to start an analysis, with its compounds, samplers "
    "and annotators.",
)
@click.argument("name", required=False, type=click.Path())
@click.option("-p", "--path", type=click.Path(), help="The same as NAME.")
@click.option(
    "--from",
    "source",
    metavar="PROJECT",
    type=click.Path(),
    help="Copy the input CSVs of this project instead of writing the example ones.",
)
def init_cmd(name: str | None, path: str | None, source: str | None) -> None:
    """Create a new project folder, NAME, with input/ and runs/, for one analysis
    (default: ./chemsampler-test, a dummy project to try things in)."""
    from ...hpc.profiles import default_name
    from ...project import create_project, find_project

    if name is not None and path is not None:
        raise click.UsageError("give the folder once: NAME or --path, not both")
    path = name if path is None else path
    # abspath, not resolve: a dangling symlink must count as taken, not be followed
    root = Path(os.path.abspath(path or DEFAULT_NAME))
    if os.path.lexists(root):
        click.secho(
            f"{root} already exists; init only creates new folders. "
            "Choose another name.",
            fg="red",
            err=True,
        )
        sys.exit(1)

    try:
        root.mkdir(parents=True)
        try:
            created = create_project(root, source)
        except (OSError, ValueError):
            # the folder is ours and half-made: leave nothing that blocks a retry
            shutil.rmtree(root, ignore_errors=True)
            raise
    except (OSError, ValueError) as e:
        click.secho(f"could not create the project in {root}: {e}", fg="red", err=True)
        sys.exit(1)

    click.secho(f"Project ready in {root}:", fg="green")
    for item in created:
        click.echo(f"  {item}")
    outer = find_project(root.parent)
    if outer is not None:
        click.secho(
            f"Note: this is inside the project {outer}; commands run inside the new "
            "folder use the new project.",
            fg="yellow",
        )
    if path is None:
        click.echo(
            f"{DEFAULT_NAME} is a dummy project; for your own, use "
            "`chemsampler init NAME`."
        )
    click.echo(
        f"Next: cd {_folder_to_enter(root)}, edit input/*.csv (`chemsampler catalog "
        "--hub` lists the models to choose from), then run `chemsampler fetch`."
    )
    try:
        default_name()
    except ValueError as e:
        if "no cluster profile" in str(e):
            advice = (
                f"{str(e).split(':')[0]}. Write one (`chemsampler config "
                "--new`, then `chemsampler config --check`), or add --local "
                "to fetch and run."
            )
        else:
            advice = f"{e} (`chemsampler config` shows the settings)."
        click.secho(f"Before fetch: {advice}", fg="yellow")
