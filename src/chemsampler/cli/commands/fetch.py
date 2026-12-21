import dataclasses
import datetime
import sys

import click

from ..create_cli import chemsampler_cli
from ..options import confirm, mode_options, project_option, resolve_mode, split_ids

#: The input lists `fetch IDS` writes; annotators.csv stays the user's.
_LISTS = ("generators", "similarity")


def _pinned(name: str) -> tuple[str, str]:
    """`eos9p57@v1` -> ("eos9p57", "v1"); the version is required."""
    from ...hub.sif import check_version

    model_id, _, version = name.partition("@")
    return model_id, check_version(model_id, version or None)


def _listed(path) -> list[tuple[str, str]] | None:
    """The (model, version) rows of a model list (none when missing), or None if
    it is not one."""
    import csv

    try:
        with open(path, newline="") as f:
            rows = [r for r in csv.reader(f) if any(c.strip() for c in r)]
    except FileNotFoundError:
        return []
    if not rows or [c.strip() for c in rows[0]] != ["model", "version"]:
        return None
    return [tuple(c.strip() for c in r) for r in rows[1:]]


@chemsampler_cli.command("fetch", short_help="Download the models' SIF images.")
@project_option
@mode_options
@click.option(
    "-f",
    "--force",
    is_flag=True,
    default=False,
    help=(
        "Do not ask: replace the project's model lists, or fetch all they list; "
        "and download again an image models-sif has rebuilt since."
    ),
)
@click.argument("ids", nargs=-1)
def fetch_cmd(
    path: str | None, hpc: str | None, local: bool, force: bool, ids: tuple[str, ...]
) -> None:
    """Fetch these models' images, ID@v1 (default: all input/*.csv lists, asking)."""
    from ...config import plan_fetch
    from ...hub.catalog import sort_by_role
    from ...hub.sif import check_version
    from ...models.annotator import RDKIT_ANNOTATORS
    from ...project import PROJECT_FILE, Project, locate_project

    try:
        names = split_ids(ids)
        in_house = [
            n for n in names if n.partition("@")[0] in (*RDKIT_ANNOTATORS, "rdkit")
        ]
        if in_house:
            raise ValueError(
                f"{', '.join(in_house)}: nothing to fetch; mw, qed and tanimoto are "
                "computed by chemsampler itself"
            )
        pinned = dict(_pinned(name) for name in names)
        root = locate_project(path)
        config = str(root / PROJECT_FILE)
        if pinned:
            roles = sort_by_role(list(pinned))
            samplers = [*roles["generators"], *roles["similarity"]]
            versions = {m: pinned[m] for m in samplers}
            _write_lists(Project.load(root).input, roles, versions, force)
            plan = _named(plan_fetch(config), roles, pinned)
        else:
            plan = plan_fetch(config)
            click.echo(f"input/*.csv list: {_what(plan)}")
            if not force and not confirm(
                "Fetch these?",
                "fetch would fetch everything listed above; run it with -f to "
                "fetch without asking",
            ):
                click.echo("Nothing fetched.")
                sys.exit(0)
        versions = {m: check_version(m, plan.versions.get(m)) for m in plan.model_ids}
        hpc = resolve_mode(hpc, local)
    except (ValueError, RuntimeError, FileNotFoundError) as e:
        click.secho(str(e), fg="red")
        sys.exit(1)
    if not versions:
        click.echo("Nothing to fetch: the inputs name no Hub model.")
        return

    try:
        results = (
            _fetch_here(versions, force)
            if hpc is None
            else _fetch_there(hpc, versions, force)
        )
    except (ValueError, RuntimeError) as e:
        click.secho(str(e), fg="red")
        sys.exit(1)

    click.echo()
    for r in results:
        line = f"{r.model_id} {r.version}: {r.status}" + (
            f" ({r.detail})" if r.detail else ""
        )
        colour = {"failed": "red", "stale": "yellow"}.get(r.status)
        click.secho(line, fg=colour)
    failed = [r.model_id for r in results if r.status == "failed"]
    if failed:
        click.secho(f"{len(failed)} image(s) failed: {', '.join(failed)}", fg="red")
        sys.exit(1)
    if any(r.status == "stale" for r in results):
        click.secho("Done; some images are older than models-sif's.", fg="yellow")
    else:
        click.secho("All images are ready.", fg="green")


def _fetch_here(versions: dict, force: bool):
    """Download into this machine's image folder (`$CHEMSAMPLER_HOME/sif`)."""
    from ... import store
    from ...hub.sif import fetch_images

    folder = store.home() / "sif"
    click.echo(f"Fetching {len(versions)} image(s) here, into {folder}")
    return fetch_images(versions, folder, force=force)


def _fetch_there(name: str, versions: dict, force: bool):
    """
    Download on the cluster, one job per image, into the profile's `sif`. The
    jobs' folders are kept here, in `$CHEMSAMPLER_HOME/fetch/<time>`.
    """
    from ... import store
    from ...hpc.executor import SlurmExecutor
    from ...hpc.profiles import load_profile
    from ...hpc.slurm import ClusterImages
    from ...hub.sif import fetch_images

    profile = load_profile(name)
    for key, what in (
        ("sif", "the folder for the models' images"),
        ("work", "a folder for the jobs' files"),
    ):
        if getattr(profile, key) is None:
            raise ValueError(
                f"profile {name!r} has no '{key}': {what}, on the cluster "
                "(see docs/hpc.md)"
            )
    stamp = datetime.datetime.now().astimezone().strftime("%Y-%m-%d_%H-%M-%S")
    folder, n = store.home() / "fetch" / stamp, 2
    while folder.exists():  # two fetches in one second
        folder, n = folder.with_name(f"{stamp}-{n}"), n + 1
    there = f"{profile.work}/fetch/{folder.name}"
    executor = SlurmExecutor(profile, folder, there=there)
    problems = executor.cluster.preflight(make=[profile.sif, there])
    if problems:
        raise ValueError(
            f"cannot fetch on the cluster of profile {name!r}:\n  - "
            + "\n  - ".join(problems)
        )
    click.echo(
        f"Fetching {len(versions)} image(s) on the cluster of profile {name!r}, "
        f"into {profile.sif}; one job per image to download"
    )
    images = ClusterImages(executor.cluster, profile.sif)
    with executor, executor.stage("fetch"):
        fetched = fetch_images(
            versions, images, run=executor.run_script, map_=executor.map, force=force
        )
    executor.clean_up()
    return fetched


def _what(plan) -> str:
    """'2 model(s): eos9taz v1, eos8nyg v1'."""
    models = [f"{m} {plan.versions.get(m, '?')}" for m in plan.model_ids]
    return f"{len(models)} model(s): {', '.join(models)}" if models else "no model"


def _write_lists(input_dir, roles: dict, versions: dict, force: bool) -> None:
    """Set generators.csv and similarity.csv to the ids, asking before a change."""
    changes = {}
    for name in _LISTS:
        path = input_dir / f"{name}.csv"
        before = _listed(path)
        wanted = [(m, versions[m]) for m in roles[name]]
        if before != wanted:
            changes[path] = (before, wanted)
    if not changes:
        return
    for path, (before, wanted) in changes.items():
        was = "not a list" if before is None else _shown(before) or "none"
        now = _shown(wanted) or "none (file removed)"
        click.echo(f"{path.name}: {was} -> {now}")
    if not force and not confirm(
        "Replace?",
        "fetch would replace the list(s) above; run it with -f to replace them "
        "without asking",
    ):
        click.echo("Left the lists as they are; nothing fetched.")
        sys.exit(0)
    for path, (_, wanted) in changes.items():
        if wanted:
            rows = "".join(f"{m},{v}\n" for m, v in wanted)
            path.write_text("model,version\n" + rows)
        else:  # a run reads a missing list as none; an empty one is an error
            path.unlink(missing_ok=True)


def _shown(pairs) -> str:
    return ", ".join(f"{m} {v}" for m, v in pairs)


def _named(plan, roles: dict, pinned: dict):
    """
    Fetch the models named, and say where they and annotators.csv disagree. An
    annotator is fetched at the version annotators.csv gives it, if it has a row.
    """
    samplers = [*roles["generators"], *roles["similarity"]]
    named = roles["annotators"]
    listed = [m for m in plan.model_ids if m not in samplers]  # annotators.csv
    versions = dict(plan.versions)
    for model_id in named:
        if model_id in listed:
            version = pinned[model_id]
            if version != versions[model_id]:
                click.secho(
                    f"input/annotators.csv lists {model_id} at {versions[model_id]}, "
                    f"not {version}: fetching {versions[model_id]}; change its row "
                    f"to use {version}.",
                    fg="yellow",
                )
            continue
        versions[model_id] = pinned[model_id]
        click.secho(
            f"{model_id} is not in input/annotators.csv: add a row with its version "
            f"({versions[model_id]}), cutoff, direction and priority before "
            "`chemsampler run`.",
            fg="yellow",
        )
    for model_id in listed:
        if model_id not in named:
            click.secho(
                f"input/annotators.csv also lists {model_id}, which you did not "
                "name: it is not fetched; name it too, or remove its row.",
                fg="yellow",
            )
    return dataclasses.replace(plan, model_ids=(*samplers, *named), versions=versions)
