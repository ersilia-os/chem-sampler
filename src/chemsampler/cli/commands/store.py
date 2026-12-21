import os

import click

from ..create_cli import chemsampler_cli

_PLACEHOLDER = "/path/to/.chemsampler"


@chemsampler_cli.command(
    "store", short_help="Show chemsampler's folder: local images and cluster profiles."
)
def store_cmd() -> None:
    """Show chemsampler's folder (this machine's images, cluster profiles) and how to move it."""
    from ... import store
    from ...hpc.profiles import HPC_FILE, load_profile, profile_names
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
            "  not created yet: `chemsampler fetch --local` or an hpc.json makes it"
        )
    else:
        fetched = ImageFolder(root / "sif").listing()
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
                f"  sif/       {len(fetched)} image(s), {size / 1e9:.1f} GB: {listed}"
            )
        else:
            click.echo(
                "  sif/       no images (for --local runs: `chemsampler fetch --local`)"
            )
        if (root / "fetch").is_dir():
            click.echo(
                "  fetch/     the job folders of `chemsampler fetch` on a cluster"
            )
        if not (root / HPC_FILE).is_file():
            click.echo(f"  {HPC_FILE}   none: write one (docs/hpc.md) or pass --local")
        else:
            try:
                names, default = profile_names()
                click.echo(f"  {HPC_FILE}   {len(names)} profile(s):")
                for name in names:
                    profile = load_profile(name)
                    mark = " (default)" if name == default else ""
                    click.echo(
                        f"    {name}{mark}: ssh {profile.ssh or '-'}, "
                        f"sif {profile.sif or '-'}, work {profile.work or '-'}"
                    )
            except ValueError as e:
                click.secho(f"  {HPC_FILE}   malformed: {e}", fg="yellow")

    click.echo()
    export = f"export {variable}={_PLACEHOLDER}"
    keep = f"echo '{export}' >> ~/.bashrc"
    click.echo("To use another folder:")
    click.echo(f"  {export:<{len(keep)}}   # this terminal")
    click.echo(f"  {keep}   # every new terminal")
    click.echo("Move the folder there first to keep its images and hpc.json.")
