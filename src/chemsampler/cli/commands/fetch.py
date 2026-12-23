import datetime
import sys

import click

from ..create_cli import chemsampler_cli
from ..options import image_options, project_option, resolve_mode, split_ids


def _pinned(name: str) -> tuple[str, str]:
    """`eos9p57@v1` -> ("eos9p57", "v1"); the version is required."""
    from ...hub.sif import check_version

    model_id, _, version = name.partition("@")
    return model_id, check_version(model_id, version or None)


def _wanted(names: list[str]) -> dict[str, str]:
    """`eos9p57@v1 ...` as model -> version, one version per model."""
    from ...hub.catalog import check_known
    from ...models.annotator import RDKIT_ANNOTATORS

    in_house = [n for n in names if n.partition("@")[0] in (*RDKIT_ANNOTATORS, "rdkit")]
    if in_house:
        raise ValueError(
            f"{', '.join(in_house)}: nothing to fetch; mw, qed and tanimoto are "
            "computed by chemsampler itself"
        )
    versions = {}
    for model_id, version in map(_pinned, names):
        if versions.setdefault(model_id, version) != version:
            raise ValueError(
                f"{model_id} is named at two versions: fetch them one at a time"
            )
    check_known(list(versions))
    return versions


@chemsampler_cli.command(
    "fetch",
    short_help="Download the models an analysis needs, to the cluster (HPC) or to "
    "this machine.",
)
@project_option
@image_options
@click.option(
    "-f",
    "--force",
    is_flag=True,
    default=False,
    help="Download again the images that were rebuilt since they were fetched.",
)
@click.argument("ids", nargs=-1)
def fetch_cmd(
    path: str | None, hpc: str | None, local: bool, force: bool, ids: tuple[str, ...]
) -> None:
    """Download the models named, ID@v1 (default: all that input/*.csv lists)."""
    from ...config import plan_fetch
    from ...hub.sif import check_version
    from ...project import PROJECT_FILE, locate_project

    try:
        names = split_ids(ids)
        if names:  # no project needed
            versions = _wanted(names)
        else:
            plan = plan_fetch(str(locate_project(path) / PROJECT_FILE))
            versions = {
                m: check_version(m, plan.versions.get(m)) for m in plan.model_ids
            }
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
    """Download into this machine's image folder (`store.local_sif`)."""
    from ... import store
    from ...hub.sif import fetch_images

    folder = store.local_sif()
    click.echo(f"{_count(versions)} for this machine, into {folder}")
    return fetch_images(versions, folder, force=force, tell=click.echo)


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
                "(see docs/config.md)"
            )
    stamp = datetime.datetime.now().astimezone().strftime("%Y-%m-%d_%H-%M-%S")
    folder, n = store.home() / "fetch" / stamp, 2
    while folder.exists():  # two fetches in one second
        folder, n = folder.with_name(f"{stamp}-{n}"), n + 1
    there = f"{profile.work}/.fetch/{folder.name}"
    executor = SlurmExecutor(profile, folder, there=there)
    problems = executor.cluster.preflight(make=[profile.sif, there])
    if problems:
        raise ValueError(
            f"cannot fetch on the cluster of profile {name!r}:\n  - "
            + "\n  - ".join(problems)
        )
    click.echo(
        f"{_count(versions)} for the cluster of profile {name!r}, into {profile.sif}"
    )
    images = ClusterImages(executor.cluster, profile.sif)
    with executor, executor.stage("fetch"):
        fetched = fetch_images(
            versions,
            images,
            run=executor.run_script,
            map_=executor.map,
            force=force,
            tell=click.echo,
        )
    executor.clean_up()
    return fetched


def _count(versions: dict) -> str:
    """'2 model(s) (eos9taz v1, eos8nyg v1)'."""
    listed = ", ".join(f"{m} {v}" for m, v in versions.items())
    return f"{len(versions)} model(s) ({listed})"
