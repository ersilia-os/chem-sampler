"""chemsampler's own folder on this machine: `$CHEMSAMPLER_HOME`, or `~/.chemsampler`.

It holds the settings of this machine (`config.json`: the cluster profiles and
where local images go), the images of the models that run here (`sif/`, unless
`config.json` names another folder) and the job folders of fetches on a cluster
(`fetch/`). Projects never hold machine paths: they read this folder.
"""

import json
import os
from pathlib import Path

from .utils.jsonfile import is_object, is_text, read_object

#: The environment variable that moves the folder.
HOME_VARIABLE = "CHEMSAMPLER_HOME"

#: The settings file, in chemsampler's folder.
CONFIG_FILE = "config.json"

#: The settings file of chemsampler before 2026-12-21, no longer read.
OLD_FILE = "hpc.json"

#: The keys `config.json` may hold at its top level.
CONFIG_KEYS = ("default", "sif", "clusters")


def home() -> Path:
    """chemsampler's folder: `$CHEMSAMPLER_HOME`, or `~/.chemsampler` without it."""
    named = os.environ.get(HOME_VARIABLE)
    return Path(named or "~/.chemsampler").expanduser()


def config_path() -> Path:
    """The settings file, in chemsampler's folder."""
    return home() / CONFIG_FILE


def read_config() -> dict | None:
    """
    The settings in `config.json`, or None when there is no such file.

    Raises
    ------
    ValueError
        If the file is malformed or has unknown keys, or only the old
        `hpc.json` is there.
    """
    path = config_path()
    if not path.is_file():
        old = home() / OLD_FILE
        if old.is_file():
            raise ValueError(
                f"{old} is no longer read: rename it {CONFIG_FILE} and put its "
                'profiles under "clusters" (keep "default" at the top; see '
                "docs/config.md)"
            )
        return None
    data = read_object(path, expected=" (see docs/config.md)")
    unknown = sorted(set(data) - set(CONFIG_KEYS))
    if unknown:
        raise ValueError(
            f"{path}: unknown key(s) {unknown}; allowed: {list(CONFIG_KEYS)} "
            '(cluster profiles go under "clusters")'
        )
    if "clusters" in data and not is_object(data["clusters"]):
        raise ValueError(f"{path}: 'clusters' must map profile names to profiles")
    sif = data.get("sif")
    if sif is not None and not (is_text(sif) and os.path.isabs(sif)):
        raise ValueError(f"{path}: 'sif' must be an absolute path on this machine")
    return data


def new_config(settings: dict) -> Path:
    """
    Write `settings` as a new `config.json`, making chemsampler's folder if needed.

    Raises
    ------
    FileExistsError
        If there is a `config.json`, or an old `hpc.json`; neither is changed.
    OSError
        If it cannot be written.
    """
    path = config_path()
    old = home() / OLD_FILE
    if old.is_file():
        raise FileExistsError(f"{old} is there: rename it {CONFIG_FILE} instead")
    path.parent.mkdir(parents=True, exist_ok=True)
    try:
        with open(path, "x") as file:  # never over one that is there
            file.write(json.dumps(settings, indent=2) + "\n")
    except FileExistsError:
        raise FileExistsError(f"{path} already exists; edit it") from None
    return path


def local_sif() -> Path:
    """
    Where the images of `--local` runs are: `config.json`'s `sif`, or
    `$CHEMSAMPLER_HOME/sif` without it.

    Raises
    ------
    ValueError
        If `config.json` is malformed.
    """
    data = read_config() or {}
    return Path(data["sif"]) if "sif" in data else home() / "sif"
