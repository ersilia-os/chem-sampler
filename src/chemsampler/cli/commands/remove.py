import sys

import click

from ..create_cli import chemsampler_cli
from ..options import (
    confirm,
    image_folder,
    image_options,
    project_option,
    quiet_logs,
    resolve_mode,
    split_ids,
    where_images,
)


@chemsampler_cli.command(
    "remove",
    short_help="Delete downloaded models to free space; your project's files stay as "
    "they are.",
)
@project_option
@image_options
@click.option(
    "-f",
    "--force",
    is_flag=True,
    default=False,
    help="Do not ask.",
)
@click.option(
    "--unused",
    is_flag=True,
    default=False,
    help="Remove every image the project's input lists do not name (at its version).",
)
@click.argument("ids", nargs=-1)
def remove_cmd(
    path: str | None,
    hpc: str | None,
    local: bool,
    force: bool,
    unused: bool,
    ids: tuple[str, ...],
) -> None:
    """
    Delete downloaded models (ID, or ID@v1 for one version) to free space, on the
    cluster or --local; your project's files stay as they are.
    """
    from ...config import plan_fetch
    from ...models.annotator import RDKIT_ANNOTATORS
    from ...project import PROJECT_FILE, find_project, locate_project

    names = split_ids(ids)
    if bool(names) == unused:
        raise click.UsageError("give model ids, or --unused: one of the two")
    in_house = [n for n in names if n in (*RDKIT_ANNOTATORS, "rdkit")]
    if in_house:
        click.secho(
            f"{', '.join(in_house)}: computed by chemsampler itself, nothing to remove",
            fg="red",
        )
        sys.exit(1)

    try:
        root = find_project() if path is None else locate_project(path)
        hpc = resolve_mode(hpc, local)
        images = image_folder(hpc)
        fetched = images.listing()
    except (ValueError, RuntimeError) as e:
        click.secho(str(e), fg="red")
        sys.exit(1)

    wanted = {}  # model id -> the version this project's inputs ask for
    if root is not None:
        try:
            with quiet_logs():
                plan = plan_fetch(str(root / PROJECT_FILE))
            wanted = {m: plan.versions[m] for m in plan.model_ids}
        except ValueError as e:
            if unused:  # what is unused cannot be judged without the lists
                click.secho(f"input/*.csv could not be read: {e}", fg="red")
                sys.exit(1)
            click.secho(f"(this project's inputs could not be read: {e})", fg="yellow")
    elif unused:
        click.secho("--unused needs a project: run it in one, or give -p", fg="red")
        sys.exit(1)

    def described(record) -> tuple[str, str]:
        return record.get("model", "?"), record.get("version", "?")

    if unused:
        chosen = [
            n
            for n, r in fetched.items()
            if wanted.get(described(r)[0]) != described(r)[1]
        ]
        absent = []
    else:
        chosen, absent = [], []
        for name in names:
            model_id, _, version = name.partition("@")
            found = [
                n
                for n, r in fetched.items()
                if described(r)[0] == model_id and version in ("", described(r)[1])
            ]
            chosen += [n for n in found if n not in chosen]
            if not found:
                absent.append(name)

    where = where_images(hpc, images)
    for name in absent:
        click.echo(f"{name}: no image on {where}")
    if not chosen:
        if absent:
            click.echo("Nothing removed.")
            sys.exit(1)
        click.echo("Nothing unused.")
        return

    click.echo(f"Removing from {where}:")
    for name in chosen:
        record = fetched[name]
        size = record.get("size")
        gb = f"{size / 1e9:.2f} GB" if isinstance(size, int) else "?"
        click.echo(f"  {name}  ({record.get('tag') or '-'}, {gb})")
        model_id, version = described(record)
        if wanted.get(model_id) == version:
            click.echo(
                f"  {model_id} {version} is used by this project: `chemsampler run` "
                "will need `chemsampler fetch` again."
            )
    click.echo(f"This frees {_gigabytes(fetched, chosen)}.")
    click.echo(
        "Other projects, and other people, may use this folder; chemsampler cannot tell."
    )
    if not force:
        try:
            agreed = confirm(
                "Remove these?",
                "remove would delete the images listed above; run it with -f to "
                "remove without asking",
            )
        except ValueError as e:
            click.secho(str(e), fg="red")
            sys.exit(1)
        if not agreed:
            click.echo("Nothing removed.")
            return

    failures = []
    for name in chosen:
        try:
            images.delete(name)
        except (OSError, RuntimeError) as e:
            failures.append((name, str(e)))
    done = [n for n in chosen if n not in dict(failures)]
    if done:
        click.echo(
            f"Removed {len(done)} image(s), {_gigabytes(fetched, done)}: "
            f"{', '.join(done)}"
        )
    for name, reason in failures:
        click.secho(f"{name}: could not be removed: {reason}", fg="red")
    if failures or absent:
        sys.exit(1)


def _gigabytes(fetched: dict, names: list[str]) -> str:
    """The size of these images together, those of unknown size left out."""
    sizes = [fetched[name].get("size") for name in names]
    return f"{sum(s for s in sizes if isinstance(s, int)) / 1e9:.2f} GB"
