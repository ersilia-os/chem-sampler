"""Cluster profiles: how `chemsampler run --hpc NAME` reaches a Slurm cluster.

They live in `hpc.json` in chemsampler's folder (`$CHEMSAMPLER_HOME`, or
`~/.chemsampler`), a file of the user, never of a project or of chemsampler
itself, since it names hosts and nodes:

    {
      "default": "mycluster",
      "mycluster": {
        "ssh": "login.example.org",
        "partition": "cpu",
        "nodes": ["node01", "node02"],
        "cpus": 4, "mem": "8G", "time": "01:00:00",
        "models": {"eos8nyg": {"mem": "16G"}}
      }
    }

`default` names the profile used when a command gets neither `--hpc NAME` nor
`--local`; a file with a single profile needs none. Every key of a profile is
optional. `mount` is for a machine that sees the cluster's files under another
folder (`{"local": "/mnt/cluster", "cluster": "/home/me"}`): chemsampler reads
and writes through the local one and gives Slurm the cluster's; without it the
paths must be the same on both. Leave `ssh` out when chemsampler runs where `sbatch` does;
inside a cluster job it is never used. `env` (an environment with chemsampler
that the nodes see) and `driver` (that job's own resources) are for running the
run itself as a job, `--detach`.
"""

import os
from dataclasses import dataclass, field
from pathlib import Path, PurePosixPath

from .. import store
from ..utils.jsonfile import is_list_of, is_object, is_text, read_object

HPC_FILE = "hpc.json"

#: The top-level key of `hpc.json` that names the profile used by default.
DEFAULT_KEY = "default"

#: A shipped example to copy and edit.
EXAMPLE = "docs/hpc.example.json"

#: What each job asks Slurm for; a profile's `models` can change them per model.
RESOURCES = ("cpus", "mem", "time")

KEYS = (
    "ssh",
    "partition",
    "qos",
    "nodes",
    *RESOURCES,
    "models",
    "env",
    "driver",
    "sif",
    "mount",
)

#: What the run's own job (`--detach`) may ask for; unset, the profile's
#: partition, QoS, nodes and time, one CPU and 2G.
DRIVER_KEYS = ("partition", "qos", "nodes", *RESOURCES)
DRIVER_DEFAULTS = {"cpus": 1, "mem": "2G"}


@dataclass(frozen=True)
class Profile:
    """One cluster, as `hpc.json` describes it."""

    name: str
    ssh: str | None = None
    partition: str | None = None
    #: Passed as `--nodelist` with `--nodes=1`: a job may run on any of them.
    nodes: tuple[str, ...] = ()
    cpus: int = 1
    mem: str | None = None
    time: str | None = None
    #: Per-model resources: model id (or `mw`, `qed`) -> {resource: value}.
    models: dict = field(default_factory=dict)
    qos: str | None = None
    #: An environment with chemsampler, visible from the nodes, for `--detach`.
    env: str | None = None
    #: The run's own job: any of `DRIVER_KEYS`.
    driver: dict = field(default_factory=dict)
    #: The folder with the models' SIF images, as the nodes see it.
    sif: str | None = None
    #: (local folder, the same folder as the cluster sees it), if they differ.
    mount: tuple[str, str] | None = None

    def cluster_path(self, path) -> str:
        """
        `path` as the cluster sees it: under `mount`'s local folder, moved to its
        cluster folder. Unchanged without a mount, outside it, or inside a
        cluster job (where every path is already the cluster's).
        """
        if self.mount is None or os.environ.get("SLURM_JOB_ID"):
            return str(path)
        return _moved(path, *self.mount)

    def local_path(self, path) -> str:
        """A cluster path (e.g. `sif`) as this machine sees it: `cluster_path` undone."""
        if self.mount is None or os.environ.get("SLURM_JOB_ID"):
            return str(path)
        local, cluster = self.mount
        return _moved(path, cluster, local)

    def resources(self, model_id: str) -> dict:
        """`cpus`, `mem` and `time` for one model: its own, else the profile's."""
        own = self.models.get(model_id, {})
        return {key: own.get(key, getattr(self, key)) for key in RESOURCES}

    def driver_resources(self) -> dict:
        """Everything the run's own job asks for: `driver`, else the defaults."""
        # a cluster may require a time limit; the models' is the one known to pass
        inherited = {
            "partition": self.partition,
            "qos": self.qos,
            "nodes": self.nodes,
            "time": self.time,
        }
        return {**inherited, **DRIVER_DEFAULTS, **self.driver}


def profiles_path() -> Path:
    """The file with the profiles, in chemsampler's folder beside the store."""
    return store.home() / HPC_FILE


def _read_profiles() -> tuple[Path, dict, str | None]:
    """The file, its profiles by name, and the name its `default` key gives."""
    path = profiles_path()
    if not path.is_file():
        raise ValueError(
            f"no cluster profile: write {path} (copy {EXAMPLE} from chemsampler "
            "and see docs/hpc.md), or pass --local to run on this machine (slow)"
        )
    data = read_object(path, expected=" of profiles by name")
    default = data.pop(DEFAULT_KEY, None)
    if default is not None and not _filled(default):
        raise ValueError(f"{path}: '{DEFAULT_KEY}' must name a profile")
    return path, data, default


def default_name() -> str:
    """
    The profile a command uses without `--hpc NAME` or `--local`: the one
    `hpc.json` names as `default`, or its only profile.

    Raises
    ------
    ValueError
        If there is no `hpc.json`, or it has several profiles and no default.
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
    """The profiles `hpc.json` defines and its default, for showing them."""
    _, data, default = _read_profiles()
    return sorted(data), default


def load_profile(name: str) -> Profile:
    """
    Read one profile from `hpc.json` in chemsampler's folder.

    Raises
    ------
    ValueError
        If the file is missing or malformed, or has no profile of that name.
    """
    path, data, _ = _read_profiles()
    if name not in data:
        known = ", ".join(sorted(data)) or "none"
        raise ValueError(f"{path} has no profile {name!r}; it has: {known}")
    return _parse(name, data[name], f"{path}: profile {name!r}")


def _parse(name: str, data, where: str) -> Profile:
    if not is_object(data):
        raise ValueError(f"{where} must be a JSON object")
    unknown = sorted(set(data) - set(KEYS))
    if unknown:
        raise ValueError(f"{where}: unknown key(s) {unknown}; allowed: {list(KEYS)}")
    for key in ("ssh", "partition", "qos", "env", "sif"):
        if key in data and not _filled(data[key]):
            raise ValueError(f"{where}: '{key}' must be text")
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
    driver = data.get("driver", {})
    if not is_object(driver):
        raise ValueError(f"{where}: 'driver' must be a JSON object")
    extra = sorted(set(driver) - set(DRIVER_KEYS))
    if extra:
        raise ValueError(
            f"{where}: driver: unknown key(s) {extra}; allowed: {list(DRIVER_KEYS)}"
        )
    for key in ("partition", "qos"):
        if key in driver and not _filled(driver[key]):
            raise ValueError(f"{where}: driver: '{key}' must be text")
    _check_nodes(driver, f"{where}: driver")
    _check_resources(driver, f"{where}: driver")
    if "nodes" in driver:
        driver = {**driver, "nodes": tuple(driver["nodes"])}
    return Profile(
        name=name,
        ssh=data.get("ssh"),
        partition=data.get("partition"),
        nodes=tuple(data.get("nodes", ())),
        cpus=data.get("cpus", 1),
        mem=data.get("mem"),
        time=data.get("time"),
        models=models,
        qos=data.get("qos"),
        env=None if "env" not in data else str(Path(data["env"]).expanduser()),
        driver=driver,
        sif=None if "sif" not in data else str(Path(data["sif"]).expanduser()),
        mount=_mount(data, where),
    )


def _moved(path, old: str, new: str) -> str:
    try:
        rest = PurePosixPath(path).relative_to(old)
    except ValueError:
        return str(path)
    return str(PurePosixPath(new) / rest)


def _mount(data: dict, where: str) -> tuple[str, str] | None:
    if "mount" not in data:
        return None
    mount = data["mount"]
    if not (
        is_object(mount)
        and set(mount) == {"local", "cluster"}
        and all(map(_filled, mount.values()))
    ):
        raise ValueError(
            f"{where}: 'mount' must be {{\"local\": <folder here>, "
            f'"cluster": <the same folder on the cluster>}}'
        )
    local = str(Path(mount["local"]).expanduser())
    if not (local.startswith("/") and mount["cluster"].startswith("/")):
        raise ValueError(f"{where}: 'mount' folders must be absolute paths")
    return local.rstrip("/") or "/", mount["cluster"].rstrip("/") or "/"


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
