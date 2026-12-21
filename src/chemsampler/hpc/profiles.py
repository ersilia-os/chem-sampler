"""Cluster profiles: how `chemsampler run --hpc NAME` reaches a Slurm cluster.

They live under `clusters` in `config.json`, in chemsampler's folder
(`$CHEMSAMPLER_HOME`, or `~/.chemsampler`): a file of the user, never of a
project or of chemsampler itself, since it names hosts and nodes. `EXAMPLE` is
one (`chemsampler config --example` prints it).

`default` names the profile used when a command gets neither `--hpc NAME` nor
`--local`; a file with a single profile needs none. chemsampler runs here and
reaches the cluster only through `ssh` (leave it out where Slurm runs here):
each job's files are copied to a folder of `work` and its results copied back,
so a project and its results stay on this machine. `sif` and `work` are paths
on the cluster. Each step of a round sends its jobs to the one of `nodes` with
the most idle CPUs.
"""

from dataclasses import dataclass, field
from pathlib import Path

from .. import store
from ..utils.jsonfile import is_list_of, is_object, is_text

#: The top-level key of `config.json` that names the profile used by default.
DEFAULT_KEY = "default"

#: A `config.json` to copy and edit (`chemsampler config --example`).
EXAMPLE = {
    "default": "mycluster",
    "clusters": {
        "mycluster": {
            "ssh": "login.example.org",
            "account": "mylab",
            "partition": "cpu",
            "qos": "normal",
            "nodes": ["node01", "node02"],
            "cpus": 4,
            "mem": "8G",
            "time": "01:00:00",
            "models": {"eos8nyg": {"mem": "16G"}},
            "sif": "/shared/sif",
            "work": "/home/me/chemsampler-work",
        }
    },
}

#: What each job asks Slurm for; a profile's `models` can change them per model.
RESOURCES = ("cpus", "mem", "time")

KEYS = (
    "ssh",
    "account",
    "partition",
    "qos",
    "nodes",
    *RESOURCES,
    "models",
    "sif",
    "work",
)

#: Keys chemsampler no longer reads, and why.
OLD_KEYS = {
    "mount": "chemsampler no longer reads the cluster's disk: files go over ssh",
    "env": "the run no longer runs as a job of its own (--detach is gone)",
    "driver": "the run no longer runs as a job of its own (--detach is gone)",
}


@dataclass(frozen=True)
class Profile:
    """One cluster, as `config.json` describes it."""

    name: str
    ssh: str | None = None
    account: str | None = None
    partition: str | None = None
    #: The nodes a job may go to: each step of a round asks for the one with the
    #: most idle CPUs (one node, never a list).
    nodes: tuple[str, ...] = ()
    cpus: int = 1
    mem: str | None = None
    time: str | None = None
    #: Per-model resources: model id (or `mw`, `qed`) -> {resource: value}.
    models: dict = field(default_factory=dict)
    qos: str | None = None
    #: The folder with the models' SIF images, on the cluster.
    sif: str | None = None
    #: The folder on the cluster where jobs' files go while a run lasts.
    work: str | None = None

    def resources(self, model_id: str) -> dict:
        """`cpus`, `mem` and `time` for one model: its own, else the profile's."""
        own = self.models.get(model_id, {})
        return {key: own.get(key, getattr(self, key)) for key in RESOURCES}


def _read_profiles() -> tuple[Path, dict, str | None]:
    """The file, its profiles by name, and the name its `default` key gives."""
    path = store.config_path()
    data = store.read_config()
    if data is None or not data.get("clusters"):
        where = path if data is not None else f"no {path}"
        raise ValueError(
            f'no cluster profile ({where}): add one under "clusters" '
            "(`chemsampler config --example` prints an example; see docs/config.md), "
            "or pass --local to run on this machine (slow)"
        )
    default = data.get(DEFAULT_KEY)
    if default is not None and not _filled(default):
        raise ValueError(f"{path}: '{DEFAULT_KEY}' must name a profile")
    return path, dict(data["clusters"]), default


def default_name() -> str:
    """
    The profile a command uses without `--hpc NAME` or `--local`: the one
    `config.json` names as `default`, or its only profile.

    Raises
    ------
    ValueError
        If `config.json` has no profile, or several and no default.
    """
    path, data, default = _read_profiles()
    if default is not None:
        if default not in data:
            raise ValueError(
                f"{path}: '{DEFAULT_KEY}' names {default!r}, not a profile"
            )
        return default
    if len(data) == 1:
        return next(iter(data))
    known = ", ".join(sorted(data)) or "none"
    raise ValueError(
        f"{path} has profiles {known} and no '{DEFAULT_KEY}': add "
        f'"{DEFAULT_KEY}": "<name>", or pass --hpc NAME (or --local)'
    )


def profile_names() -> tuple[list[str], str | None]:
    """The profiles `config.json` defines and its default, for showing them."""
    _, data, default = _read_profiles()
    return sorted(data), default


def load_profile(name: str) -> Profile:
    """
    Read one profile from `config.json` in chemsampler's folder.

    Raises
    ------
    ValueError
        If the file is missing or malformed, or has no profile of that name.
    """
    path, data, _ = _read_profiles()
    if name not in data:
        known = ", ".join(sorted(data)) or "none"
        raise ValueError(f"{path} has no profile {name!r}; it has: {known}")
    return _parse(name, data[name], f"{path}: clusters.{name}")


def _parse(name: str, data, where: str) -> Profile:
    if not is_object(data):
        raise ValueError(f"{where} must be a JSON object")
    old = [f"'{key}' ({OLD_KEYS[key]})" for key in sorted(set(data) & set(OLD_KEYS))]
    if old:
        raise ValueError(f"{where}: remove {', '.join(old)}; see docs/config.md")
    unknown = sorted(set(data) - set(KEYS))
    if unknown:
        raise ValueError(f"{where}: unknown key(s) {unknown}; allowed: {list(KEYS)}")
    for key in ("ssh", "account", "partition", "qos", "sif", "work"):
        if key in data and not _filled(data[key]):
            raise ValueError(f"{where}: '{key}' must be text")
    for key in ("sif", "work"):
        if key in data and not data[key].startswith("/"):
            raise ValueError(
                f"{where}: '{key}' must be an absolute path on the cluster"
            )
    _check_nodes(data, where)
    _check_resources(data, where)
    models = data.get("models", {})
    if not is_object(models):
        raise ValueError(f"{where}: 'models' must map model ids to resources")
    for model_id, own in models.items():
        inner = f"{where}: models.{model_id}"
        if not is_object(own):
            raise ValueError(f"{inner} must be a JSON object")
        extra = sorted(set(own) - set(RESOURCES))
        if extra:
            raise ValueError(
                f"{inner}: unknown key(s) {extra}; allowed: {list(RESOURCES)}"
            )
        _check_resources(own, inner)
    return Profile(
        name=name,
        ssh=data.get("ssh"),
        account=data.get("account"),
        partition=data.get("partition"),
        nodes=tuple(data.get("nodes", ())),
        cpus=data.get("cpus", 1),
        mem=data.get("mem"),
        time=data.get("time"),
        models=models,
        qos=data.get("qos"),
        sif=_folder(data.get("sif")),
        work=_folder(data.get("work")),
    )


def _folder(value: str | None) -> str | None:
    return None if value is None else value.rstrip("/") or "/"


def _check_nodes(data: dict, where: str) -> None:
    if "nodes" in data and not (
        is_list_of(data["nodes"], str) and all(map(_filled, data["nodes"]))
    ):
        raise ValueError(f"{where}: 'nodes' must be a list of node names")


def _check_resources(data: dict, where: str) -> None:
    cpus = data.get("cpus", 1)
    if isinstance(cpus, bool) or not isinstance(cpus, int) or cpus < 1:
        raise ValueError(f"{where}: 'cpus' must be a whole number, 1 or more")
    for key in ("mem", "time"):
        if key in data and not _filled(data[key]):
            raise ValueError(f"{where}: '{key}' must be text, as sbatch takes it")


def _filled(value) -> bool:
    return is_text(value) and value.strip() != ""
