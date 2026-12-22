import json
import os
import shlex
import sys
from pathlib import Path

import click

from ..create_cli import chemsampler_cli

_PLACEHOLDER = "/path/to/.chemsampler"


@chemsampler_cli.command(
    "config",
    short_help="Show, create or check the settings for running models, on this machine "
    "or on a cluster (HPC).",
)
@click.option(
    "--new",
    is_flag=True,
    help="Write an example config.json in chemsampler's folder, to edit; never over "
    "one that is there.",
)
@click.option(
    "--check",
    is_flag=True,
    help="Check a cluster profile over ssh (Slurm, account, nodes, folders) and "
    "list run folders left in its work folder; no jobs.",
)
@click.option(
    "--job",
    is_flag=True,
    help="With --check: also send one short job, to check that a node sees the "
    "profile's folders and runs an image.",
)
@click.option(
    "--hpc",
    metavar="NAME",
    help="The profile --check checks (default: config.json's `default`).",
)
@click.option(
    "--local",
    is_flag=True,
    help="With --check: check this machine for --local runs instead of a cluster.",
)
@click.option("--example", is_flag=True, help="Print that example without writing it.")
def config_cmd(
    new: bool, check: bool, job: bool, hpc: str | None, local: bool, example: bool
) -> None:
    """Show chemsampler's folder and its config.json (cluster profiles, local images), write a first one with --new, or check a cluster profile (or this machine, with --local) with --check."""
    from ...hpc.profiles import EXAMPLE

    if sum((new, check, example)) > 1:
        click.secho("give only one of --new, --check and --example", fg="red", err=True)
        sys.exit(1)
    if example:
        click.echo(json.dumps(EXAMPLE, indent=2))
        return
    if hpc is not None and local:
        click.secho("give --hpc NAME or --local, not both", fg="red", err=True)
        sys.exit(1)
    if job and (local or not check):
        click.secho("--job goes with --check, on a cluster", fg="red", err=True)
        sys.exit(1)
    if new and (hpc is not None or local):
        click.secho("--hpc and --local go with --check", fg="red", err=True)
        sys.exit(1)
    if new:
        sys.exit(_new(EXAMPLE))
    if check:
        sys.exit(_check_here() if local else _check(hpc, job))
    if hpc is not None or local:
        click.secho("--hpc and --local go with --check", fg="red", err=True)
        sys.exit(1)
    _show()


def _new(example: dict) -> int:
    """Write the example `config.json` and say what to do with it. 0 if written."""
    from ... import store

    try:
        path = store.new_config(example)
    except OSError as e:
        click.secho(str(e), fg="red", err=True)
        return 1
    click.secho(f"Example settings written to {path}", fg="green")
    click.echo(
        "Next: put your cluster's values in it (docs/config.md says what each key "
        "is; only `sif` and `work` are needed, delete what you do not use), then run "
        "`chemsampler config --check`."
    )
    return 0


def _show() -> None:
    from ... import store
    from ...hpc.profiles import load_profile, profile_names
    from ...hub.sif import ImageFolder

    root = store.home()
    variable = store.HOME_VARIABLE
    source = (
        f"set by ${variable}"
        if os.environ.get(variable)
        else f"the default: ${variable} is not set"
    )
    click.echo(f"chemsampler's folder: {root}   ({source})")
    if not root.is_dir():
        click.echo(
            "  not created yet: `chemsampler config --new` or "
            "`chemsampler fetch --local` makes it"
        )
    try:
        data = store.read_config()
    except ValueError as e:
        click.secho(f"  {store.CONFIG_FILE}   malformed: {e}", fg="yellow")
        data = {}
        clusters = False
    else:
        clusters = bool(data and data.get("clusters"))
        if data is None:
            click.echo(
                f"  {store.CONFIG_FILE}   none: write one "
                "(`chemsampler config --new`, docs/config.md) or pass --local"
            )
        elif not clusters:
            click.echo(f"  {store.CONFIG_FILE}   no cluster profile: runs need --local")

    if clusters:
        try:
            names, default = profile_names()
            click.echo(f"  {store.CONFIG_FILE}   {len(names)} cluster profile(s):")
            for name in names:
                p = load_profile(name)
                mark = " (default)" if name == default else ""
                click.echo(f"    {name}{mark}")
                click.echo(
                    f"      ssh {p.ssh or '-'}, account {p.account or '-'}, "
                    f"partition {p.partition or '-'}, qos {p.qos or '-'}"
                )
                click.echo(
                    f"      nodes {', '.join(p.nodes) or '-'}; each job: {p.cpus} "
                    f"CPU(s), mem {p.mem or '-'}, time {p.time or '-'}"
                )
                for model, own in p.models.items():
                    asked = ", ".join(f"{key} {value}" for key, value in own.items())
                    click.echo(f"      {model}: {asked or '-'}")
                click.echo(f"      sif  {p.sif or '-'}")
                click.echo(f"      work {p.work or '-'}")
        except ValueError as e:
            click.secho(f"  {store.CONFIG_FILE}   malformed: {e}", fg="yellow")

    try:
        folder = store.local_sif()
    except ValueError:
        folder = None
    if folder is not None:
        fetched = ImageFolder(folder).listing() if folder.is_dir() else {}
        if fetched:
            size = sum(
                r.get("size", 0)
                for r in fetched.values()
                if isinstance(r.get("size"), int)
            )
            listed = ", ".join(
                f"{r.get('model')} {r.get('version')}" for r in fetched.values()
            )
            click.echo(
                f"  local images: {len(fetched)}, {size / 1e9:.1f} GB in {folder}: "
                f"{listed}"
            )
        else:
            click.echo(
                f"  local images: none in {folder} (`chemsampler fetch --local`)"
            )
    if (root / "fetch").is_dir():
        click.echo("  fetch/     the job folders of `chemsampler fetch` on a cluster")

    if data is not None:  # someone with settings has chosen the folder
        return
    click.echo()
    export = f"export {variable}={_PLACEHOLDER}"
    keep = f"echo '{export}' >> ~/.bashrc"
    click.echo("To use another folder:")
    click.echo(f"  {export:<{len(keep)}}   # this terminal")
    click.echo(f"  {keep}   # every new terminal")


def _check(hpc: str | None, job: bool = False) -> int:
    """
    Check one cluster profile, with a job too if `job`; print what was found.
    0 if it is ready, else 1.
    """
    from ...hpc.profiles import load_profile
    from ...hpc.slurm import Cluster, ClusterImages
    from ..options import resolve_mode

    try:
        name = resolve_mode(hpc, local=False)
        profile = load_profile(name)
    except ValueError as e:
        click.secho(str(e), fg="red", err=True)
        return 1
    cluster = Cluster(profile)
    click.echo(f"Checking profile {name!r} on {cluster.where}...")
    problems = [
        f"no '{key}': {what} (see docs/config.md)"
        for key, what in (
            ("sif", "the folder of the models' images, on the cluster"),
            ("work", "a folder on the cluster for the jobs' files"),
        )
        if getattr(profile, key) is None
    ]
    try:
        problems += cluster.preflight(
            folders=[profile.sif] if profile.sif else [],
            make=[profile.work] if profile.work else [],
        )
    except RuntimeError as e:
        problems.append(str(e))
    if problems:
        click.secho(f"Profile {name!r} is not ready:", fg="red")
        for problem in problems:
            click.echo(f"  - {problem}")
        return 1
    try:
        images = ClusterImages(cluster, profile.sif).listing()
    except RuntimeError as e:
        click.secho(f"Could not list the images in {profile.sif}: {e}", fg="red")
        return 1
    click.echo(
        f"  {len(images)} image(s) in {profile.sif}; jobs' files in {profile.work}"
    )
    _leftovers(cluster, profile.work)
    if job:
        try:
            problems = _check_job(cluster, profile)
        except KeyboardInterrupt:
            click.secho("\nInterrupted: the job check did not finish.", fg="yellow")
            return 1
        if problems:
            click.secho(f"Profile {name!r} is not ready:", fg="red")
            for problem in problems:
                click.echo(f"  - {problem}")
            return 1
    click.secho(f"Profile {name!r} is ready.", fg="green")
    return 0


#: What the job of `--job` runs on a node: a table of `problem` rows, and the
#: `image` it tried. It starts the smallest image as a model's job would and has
#: it write in the job's folder.
_JOB = """\
sif={sif}
out=output.partial.csv
echo what,detail > "$out"
note() {{ printf '%s,"%s"\\n' "$1" "$(printf %s "$2" | tr '\\n"' '  ')" >> "$out"; }}
[ -d "$sif" ] || note problem "no folder $sif on the node"
image=$(ls -rS "$sif"/*.sif 2>/dev/null | head -n 1)
if ! command -v singularity >/dev/null; then
  note problem "command not found on the node: singularity"
elif [ -n "$image" ]; then
  if said=$(singularity exec --cleanenv --bind "$PWD" "$image" \\
      bash -c 'echo ok > "$1/written"' _ "$PWD" 2>&1) && [ -s written ]; then
    note image "$(basename "$image")"
  else
    note problem "singularity could not run $image: $(printf %s "$said" | tail -c 300)"
  fi
fi
"""


def _check_job(cluster, profile) -> list[str]:
    """
    Send one short job, as a run sends its own, and wait for it: the problems a
    node has with the profile's folders and singularity (none: it is fine).
    """
    import secrets
    import shutil
    import tempfile

    from ...hpc.executor import SlurmExecutor

    here = tempfile.mkdtemp(prefix="chemsampler-check-")
    there = f"{profile.work}/.check/{secrets.token_hex(3)}"
    executor = SlurmExecutor(profile, here, there=there, cluster=cluster)
    try:
        with executor, executor.stage("check"):
            found = executor.run_script(
                "check", _JOB.format(sif=shlex.quote(profile.sif))
            )
    except RuntimeError as e:  # its log is in `here`, which stays
        return [
            f"the job failed: {e}",
            f"if it left no log, the node may not see {profile.work}",
        ]
    finally:
        executor.clean_up()
    [record] = json.loads((Path(here) / "jobs.json").read_text())["jobs"]
    shutil.rmtree(here, ignore_errors=True)
    problems = list(found.detail[found.what == "problem"])
    if not problems:
        ran = "".join(f" and runs {i}" for i in found.detail[found.what == "image"])
        ran = ran or "; no image there to try (`chemsampler fetch`)"
        click.echo(f"  Node {record['node'] or '?'} sees sif and work{ran}.")
    return [f"on node {record['node'] or '?'}: {p}" for p in problems]


#: Lines `_leftovers` prints at most.
_SHOWN = 10


def _leftovers(cluster, work: str) -> None:
    """
    List the folders left in `work`: runs' (`<project>/<run>`), fetches'
    (`.fetch/<stamp>`) and checks' (`.check/<id>`), with their date and size.
    Each deletes its own when it finishes, so these are stopped or failed ones,
    or ones still going.
    """
    script = (
        f"cd {shlex.quote(work)} 2>/dev/null || exit 0\n"
        "for d in */*/ .fetch/*/ .check/*/; do\n"
        '  [ -d "$d" ] || continue\n'
        '  printf "%s\\t%s\\t%s\\n" "$(date -r "$d" +%F)" '
        '"$(du -sk "$d" | cut -f1)" "${d%/}"\n'
        "done\n"
    )
    try:
        text = cluster.shell(script)
    except RuntimeError as e:
        click.secho(f"  Could not list the folders in {work}: {e}", fg="yellow")
        return
    found = sorted(
        line.split("\t") for line in text.splitlines() if line.count("\t") == 2
    )
    if not found:
        click.echo(f"  No run folders left in {work}.")
        return
    total = sum(int(kb) for _, kb, _ in found if kb.isdigit()) / 1024
    click.echo(f"  {len(found)} folder(s) left in {work} ({total:.1f} MB):")
    for day, kb, folder in found[:_SHOWN]:
        size = int(kb) / 1024 if kb.isdigit() else 0.0
        click.echo(f"    {day}  {size:6.1f} MB  {folder}")
    if len(found) > _SHOWN:
        click.echo(f"    ...and {len(found) - _SHOWN} more")
    click.echo(
        "  Finished runs delete their own: these were stopped, failed or are still "
        "going. Finish one with `chemsampler resume <id>`, or delete it by hand."
    )


#: What `--local` runs need here: singularity runs the images; fetch downloads
#: with curl and checks with sha256sum.
_LOCAL_COMMANDS = ("singularity", "curl", "sha256sum")


def _check_here() -> int:
    """Check this machine for `--local` runs; print what was found. 0 if ready."""
    import shutil

    from ... import store
    from ...hub.sif import ImageFolder

    click.echo("Checking this machine for --local runs...")
    problems = [
        f"command not found here: {name}"
        + (" (Apptainer provides it)" if name == "singularity" else "")
        for name in _LOCAL_COMMANDS
        if shutil.which(name) is None
    ]
    try:
        folder = store.local_sif()
    except ValueError as e:
        problems.append(str(e))
        folder = None
    if folder is not None:
        try:
            folder.mkdir(parents=True, exist_ok=True)
        except OSError as e:
            problems.append(f"cannot make {folder}: {e}")
    if problems:
        click.secho("This machine is not ready:", fg="red")
        for problem in problems:
            click.echo(f"  - {problem}")
        return 1
    images = ImageFolder(folder).listing()
    click.echo(f"  {len(images)} image(s) in {folder}")
    click.secho("This machine is ready for --local runs.", fg="green")
    return 0
