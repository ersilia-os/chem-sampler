"""Options shared by several commands."""

import sys

import click

#: The project a command works on. Everything else about where things are is in
#: its `chemsampler.json`, written by `chemsampler init`.
project_option = click.option(
    "-p",
    "--path",
    "path",
    default=None,
    type=click.Path(exists=True, file_okay=False),
    help=(
        "The project folder, or a folder in it. "
        "Default: the project around your current folder."
    ),
)


def can_ask() -> bool:
    """Whether a person can answer a question (not a script or a pipe)."""
    return sys.stdin.isatty()


def split_ids(ids) -> list[str]:
    """Ids given with spaces, commas or both, each once, in order."""
    pieces = [piece.strip() for arg in ids for piece in arg.split(",")]
    return list(dict.fromkeys(piece for piece in pieces if piece))


def confirm(question: str, refusal: str) -> bool:
    """Ask a yes/no question, or refuse (ValueError) when nobody can answer."""
    if not can_ask():
        raise ValueError(refusal)
    return click.confirm(question, default=False)


def mode_options(command):
    """
    `--hpc NAME` and `--local`, for a command that runs models. Without either,
    the models run on the cluster `hpc.json` names as default (`resolve_mode`).
    """
    command = click.option(
        "--local",
        is_flag=True,
        default=False,
        help="Run the models on this machine instead of a cluster (slow).",
    )(command)
    return click.option(
        "--hpc",
        metavar="NAME",
        default=None,
        help="Cluster profile from hpc.json (default: its `default`; see docs/hpc.md).",
    )(command)


def resolve_mode(hpc: str | None, local: bool) -> str | None:
    """
    The cluster profile to use, or None to run here.

    Raises
    ------
    ValueError
        If both `--hpc` and `--local` are given, or no profile is known.
    """
    if local:
        if hpc is not None:
            raise ValueError("give --hpc NAME or --local, not both")
        return None
    if hpc is not None:
        return hpc
    from ..hpc.profiles import default_name

    return default_name()


#: Said once when a command runs its models here.
LOCAL_WARNING = (
    "--local: every model runs on this machine, one after another; this is slow. "
    "A cluster profile is recommended (docs/hpc.md)."
)
