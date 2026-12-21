import sys

import click

from ..create_cli import chemsampler_cli
from ..options import (
    image_folder,
    image_options,
    project_option,
    quiet_logs,
    resolve_mode,
    where_images,
)

_ROLES = ["generators", "similarity", "annotators"]


@chemsampler_cli.command(
    "catalog",
    short_help="List the fetched images, or the Hub's models; refresh the catalog.",
)
@project_option
@image_options
@click.option(
    "--hub",
    is_flag=True,
    default=False,
    help="List what the Ersilia Model Hub offers instead.",
)
@click.option(
    "--role",
    type=click.Choice(_ROLES),
    default=None,
    help="Only this kind of model.",
)
@click.option(
    "--update",
    is_flag=True,
    default=False,
    help="Rebuild the bundled catalog from the Hub (needs a network).",
)
def catalog_cmd(
    path: str | None,
    hpc: str | None,
    local: bool,
    hub: bool,
    role: str | None,
    update: bool,
) -> None:
    """
    List the images fetched on the cluster (or --local, here), marking those
    this project uses; or the Hub's models (--hub); or refresh the catalog.
    """
    if update:
        if hub or role:
            click.secho("--update cannot be combined with --hub or --role.", fg="red")
            sys.exit(2)
        _update()
        return

    from ...project import PROJECT_FILE, find_project, locate_project

    try:
        root = find_project() if path is None else locate_project(path)
        config = None if root is None else str(root / PROJECT_FILE)
        hpc = resolve_mode(hpc, local)
        images = image_folder(hpc)
    except ValueError as e:
        if not hub:
            click.secho(str(e), fg="red")
            sys.exit(1)
        images = None  # the Hub's list needs no images: they are only marked
    try:
        fetched = {} if images is None else images.listing()
    except RuntimeError as e:
        click.secho(f"could not read the images on {images.where}: {e}", fg="red")
        sys.exit(1)

    if hub:
        _show_hub({r.get("model") for r in fetched.values()}, role)
    else:
        click.echo(f"Images on {where_images(hpc, images)}")
        _show_images(fetched, role, config, hpc)


def _read_catalog():
    """The bundled catalog, or None (with a hint) if it cannot be read."""
    from ...hub import catalog as hub_catalog

    try:
        return hub_catalog.read_catalog()
    except ValueError as e:
        click.secho(str(e), fg="yellow")
        return None


def _show_images(fetched: dict, role, config, hpc) -> None:
    from ...config import plan_fetch

    wanted = {}  # model id -> the version this project's inputs ask for
    if config is not None:  # outside a project there are no inputs to mark
        try:
            with quiet_logs():
                plan = plan_fetch(config)
            wanted = {m: plan.versions[m] for m in plan.model_ids}
        except ValueError as e:
            click.secho(f"(this project's inputs could not be read: {e})", fg="yellow")

    catalog = _read_catalog()
    known = {} if catalog is None else {e.identifier: e for e in catalog.entries}
    rows = []
    for record in fetched.values():
        model_id, version = record.get("model", "?"), record.get("version", "?")
        entry = known.get(model_id)
        kind = entry.role if entry else "-"
        if role is not None and kind != role:
            continue
        used = "yes" if wanted.get(model_id) == version else "no"
        size = record.get("size")
        rows.append(
            (
                kind,
                model_id,
                version,
                used,
                record.get("tag") or "-",
                "-" if not isinstance(size, int) else f"{size / 1e9:.2f} GB",
                str(record.get("fetched", "-"))[:10],
                entry.title if entry else "",
            )
        )
    have = {(r[1], r[2]) for r in rows}
    missing = [
        f"{m} {v}"
        for m, v in wanted.items()
        if (m, v) not in have
        and (role is None or (known.get(m) and known[m].role == role))
    ]

    if rows:
        rows.sort(key=lambda r: (_ROLES.index(r[0]) if r[0] in _ROLES else 9, r[1]))
        header = ("role", "model", "version", "used", "release", "size", "fetched", "")
        widths = [max(len(r[i]) for r in [header, *rows]) for i in range(7)]
        for line in [header, *rows]:
            cells = [f"{cell:<{widths[i]}}" for i, cell in enumerate(line[:7])]
            click.echo(f"  {'  '.join(cells)}  {line[7]}".rstrip())
        total = sum(
            r.get("size", 0) for r in fetched.values() if isinstance(r.get("size"), int)
        )
        click.echo(f"{len(rows)} image(s); {total / 1e9:.1f} GB in the folder.")
    else:
        click.echo(
            "No images here yet. Run `chemsampler fetch` in a project to get some, "
            "or `chemsampler catalog --hub` to see what exists."
        )
    if missing:
        fetch = "chemsampler fetch" + (" --local" if hpc is None else f" --hpc {hpc}")
        click.secho(
            f"This project uses {len(missing)} model(s) not fetched there: "
            f"{', '.join(missing)}. Run `{fetch}`.",
            fg="yellow",
        )


def _show_hub(fetched: set, role) -> None:
    from ...hub.catalog import ROLES, SIMILARITY_MODEL_IDS

    catalog = _read_catalog()
    if catalog is None:
        sys.exit(1)
    entries = sorted(
        (e for e in catalog.entries if role is None or e.role == role),
        key=lambda e: (ROLES.index(e.role), e.identifier),
    )
    click.echo(
        f"The Ersilia Model Hub, as of the catalog built {catalog.built} "
        f"(ersilia {catalog.ersilia_version})"
    )
    if role is None:
        for each in ROLES:
            present = sum(
                1 for e in entries if e.role == each and e.identifier in fetched
            )
            click.echo(
                f"  {each:<11} {catalog.count(each):>4} models, {present} fetched"
            )
        click.echo("List one kind with --role generators|similarity|annotators.")
        return

    width = max((len(e.identifier) for e in entries), default=5)
    for e in entries:
        notes = []
        if e.identifier in fetched:
            notes.append("fetched")
        if e.role == "similarity" and e.identifier not in SIMILARITY_MODEL_IDS:
            notes.append("not supported by chemsampler")
        suffix = f"  [{', '.join(notes)}]" if notes else ""
        click.echo(f"  {e.identifier:<{width}}  {e.title}{suffix}")
    click.echo(f"{len(entries)} {role}.")


def _update() -> None:
    from ...hub import catalog

    click.echo("Querying the Ersilia Model Hub (about 20 s)...")
    try:
        result = catalog.update_catalog()
    except RuntimeError as e:
        click.secho(f"{e}\nThe existing catalog was left untouched.", fg="red")
        sys.exit(1)
    except OSError as e:
        click.secho(
            f"could not write {catalog.CATALOG_PATH}: {e}\n"
            "Run `catalog --update` from a development checkout (pip install -e .).",
            fg="red",
        )
        sys.exit(1)

    counts = ", ".join(f"{result.catalog.count(r)} {r}" for r in catalog.ROLES)
    if not result.written:
        click.secho(
            f"Catalog is up to date: {counts} (built {result.catalog.built}).",
            fg="green",
        )
        return

    if result.previous is None:
        click.secho(f"Catalog created: {counts}.", fg="green")
    else:
        click.secho(
            f"Catalog updated (was built {result.previous.built}): {counts}.",
            fg="green",
        )
        for label, entries in (
            ("new", result.diff.added),
            ("removed", result.diff.removed),
        ):
            for each in catalog.ROLES:
                models = [e for e in entries if e.role == each]
                if models:
                    listed = ", ".join(f"{e.identifier} ({e.title})" for e in models)
                    click.echo(f"  {label} {each}: {listed}")
    click.echo(f"Commit {catalog.CATALOG_PATH} to share it.")
