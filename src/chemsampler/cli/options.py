"""Options shared by several commands."""

import contextlib
import logging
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


def check_smiles(option: str, smiles: str, hint: str = "") -> None:
    """Refuse (ValueError) what is not one SMILES RDKit can read."""
    from rdkit import Chem

    # RDKit would read "CCO CCN" as CCO, the rest being a name
    spaced = any(c.isspace() for c in smiles.strip())
    if spaced or not smiles.strip() or Chem.MolFromSmiles(smiles) is None:
        raise ValueError(
            f"{option} takes one SMILES; RDKit cannot read {smiles!r} as one{hint}"
        )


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
    the models run on the cluster `config.json` names as default (`resolve_mode`).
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
        help="Cluster profile from config.json (default: its `default`; see docs/config.md).",
    )(command)


@contextlib.contextmanager
def quiet_logs(level: int = logging.WARNING):
    """Hide the lines logged below `level`: a listing should print only itself."""
    from ..utils.logging import logger

    previous = logger.logger.level
    logger.logger.setLevel(level)
    try:
        yield
    finally:
        logger.logger.setLevel(previous)


def image_options(command):
    """`--hpc NAME` and `--local`, for a command that looks at fetched images."""
    command = click.option(
        "--local",
        is_flag=True,
        default=False,
        help="The images on this machine instead of a cluster's.",
    )(command)
    return click.option(
        "--hpc",
        metavar="NAME",
        default=None,
        help="Cluster profile from config.json (default: its `default`; see docs/config.md).",
    )(command)


def image_folder(hpc: str | None):
    """
    The images' folder of a mode: this machine's (`$CHEMSAMPLER_HOME/sif`) for
    None, else the `sif` folder of cluster profile `hpc`, reached over ssh.

    Raises
    ------
    ValueError
        If the profile is unknown or has no `sif`.
    """
    if hpc is None:
        from .. import store
        from ..hub.sif import ImageFolder

        return ImageFolder(store.local_sif())
    from ..hpc.profiles import load_profile
    from ..hpc.slurm import Cluster, ClusterImages

    profile = load_profile(hpc)
    if profile.sif is None:
        raise ValueError(
            f"profile {hpc!r} has no 'sif': the folder of the models' images, on "
            "the cluster (see docs/config.md)"
        )
    return ClusterImages(Cluster(profile), profile.sif)


def where_images(hpc: str | None, images) -> str:
    """'this machine (/path)' or "the cluster of profile 'x' (/path)"."""
    if hpc is None:
        return f"this machine ({images.where})"
    return f"the cluster of profile {hpc!r} ({images.where})"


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
    "--local: every seed and model runs on this machine, one after another, so this "
    "may be slow. To run them side by side, set up a cluster: start from "
    "`chemsampler config --new` (docs/config.md)."
)
