import json
import os
import sys
from pathlib import Path

import pytest

from chemsampler import store
from chemsampler.hub.envs import RDKIT_ENV, write_marker
from chemsampler.project import Project, create_project

#: One Hub model of each kind, no RDKit rows and no seed: what tests of other
#: features build on, so they do not change whenever `init`'s templates do.
MINIMAL_INPUTS = {
    "similarity.csv": "model,version\neos8nyg,v1\n",
    "generators.csv": "model,version\neos9taz,v1\n",
    "annotators.csv": (
        "source,model,version,cutoff,direction,priority\n"
        "ersilia,eos4zfy,v1,0.0,higher,primary\n"
    ),
}

#: Stands in for singularity: `exec [options] IMAGE COMMAND...` runs COMMAND here,
#: once the image file is found: with `--cleanenv`, in an empty environment but
#: PATH (an image brings its own), plus the `--env` variables. So the command
#: line chemsampler builds is the one that runs, without a container.
FAKE_SINGULARITY = """#!/bin/bash
[ "$1" = exec ] || { echo "fake singularity: only exec" >&2; exit 2; }
shift
variables=()
clean=()
while [[ "$1" == --* ]]; do
  case "$1" in
    --cleanenv) clean=(-i "PATH=$PATH"); shift ;;
    --bind) shift 2 ;;
    --env) IFS=, read -ra variables <<< "$2"; shift 2 ;;
    *) echo "fake singularity: unknown option $1" >&2; exit 2 ;;
  esac
done
[ -f "$1" ] || { echo "fake singularity: no image $1" >&2; exit 255; }
shift
exec env "${clean[@]}" "${variables[@]}" "$@"
"""

#: A model that gives each input molecule a score of 1: `make_image`'s default.
ECHO_RUN_SH = """#!/bin/bash
python -c '
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1])))
with open(sys.argv[2], "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["smiles", "score"])
    for r in rows:
        w.writerow([r["smiles"], 1.0])
' "$2" "$3"
"""


def make_project(root):
    """`create_project`, with `MINIMAL_INPUTS` in place of the templates."""
    created = create_project(root)
    folder = Project.load(root).input
    (folder / "smiles.csv").unlink()
    for name, text in MINIMAL_INPUTS.items():
        (folder / name).write_text(text)
    return created


def make_image(folder, model_id, version="v1", run_sh=ECHO_RUN_SH, tag=None):
    """
    A fetched image in `folder`, as `chemsampler fetch` leaves it: the image file
    and its record. The record's model folder is a real one beside it, holding
    `run_sh`, which the fake singularity runs. Returns the record.
    """
    folder = Path(folder)
    framework = folder / ".frameworks" / f"{model_id}_{version}"
    framework.mkdir(parents=True, exist_ok=True)
    (framework / "run.sh").write_text(run_sh)
    name = f"{model_id}_{version}.sif"
    (folder / name).write_text("not an image")
    tag = tag or f"{version}.0.0"
    record = {
        "model": model_id,
        "version": version,
        "image": name,
        "url": f"https://models-sif.s3.amazonaws.com/{name}",
        "etag": "etag",
        "size": 12,
        "sha256": f"sha-{model_id}-{tag}",
        "docker": f"ersiliaos/{model_id}:{tag}",
        "tag": tag,
        "framework": str(framework),
        "consistency": "Fixed",
        "fetched": "2026-12-21T00:00:00+00:00",
    }
    (folder / f"{name}.json").write_text(json.dumps(record))
    return record


def make_rdkit_env(envs_dir):
    """
    A finished `rdkit` environment in `envs_dir`, as `fetch rdkit` leaves it.

    Its `python` is the one running the tests, which has RDKit, so the RDKit
    annotators really run in a process of their own, with this environment.
    """
    env = envs_dir / RDKIT_ENV
    (env / "bin").mkdir(parents=True, exist_ok=True)
    python = env / "bin" / "python"
    python.write_text(f'#!/bin/bash\nexec {sys.executable} "$@"\n')
    python.chmod(0o755)
    write_marker(env, model=RDKIT_ENV)
    return env


@pytest.fixture(autouse=True)
def store_root(tmp_path, monkeypatch):
    """
    Point chemsampler's folder somewhere harmless for every test.

    Without this a test would read, and `fetch` would write, the real
    `~/.chemsampler` (or `$CHEMSAMPLER_HOME`) of whoever runs the suite.
    """
    root = tmp_path / "store"
    monkeypatch.setenv(store.HOME_VARIABLE, str(root))
    # a suite run inside a Slurm job must not look like a cluster run
    monkeypatch.delenv("SLURM_JOB_ID", raising=False)
    return root


@pytest.fixture(autouse=True)
def no_s3(monkeypatch):
    """No test reaches models-sif: one that means to fakes `remote` itself."""
    from chemsampler.hub import sif

    def refuse(name, timeout=30):
        raise RuntimeError(f"a test asked models-sif about {name}")

    monkeypatch.setattr(sif, "remote", refuse)


@pytest.fixture(autouse=True)
def fake_singularity(tmp_path_factory, monkeypatch):
    """Put `FAKE_SINGULARITY` first on PATH, for every test (and the tests' python)."""
    bin_dir = tmp_path_factory.mktemp("fake-bin")
    script = bin_dir / "singularity"
    script.write_text(FAKE_SINGULARITY)
    script.chmod(0o755)
    path = os.pathsep.join(
        [str(bin_dir), str(Path(sys.executable).parent), os.environ.get("PATH", "")]
    )
    monkeypatch.setenv("PATH", path)
    return script


@pytest.fixture
def fake_images(store_root):
    """Make models look fetched for a local run: images in the store's `sif/`."""

    def fetch(*model_ids, version="v1", **kwargs):
        return {
            m: make_image(store_root / "sif", m, version, **kwargs) for m in model_ids
        }

    return fetch


@pytest.fixture
def fake_fetch(store_root):
    """
    Make models look fetched into the test store the old way (a clone folder and
    an environment), for `catalog`, `store` and `remove`, which still list them.
    """

    def fetch(*model_ids, complete=True):
        for model_id in model_ids:
            (store_root / "models" / model_id).mkdir(parents=True)
            env = store_root / "envs" / model_id
            env.mkdir(parents=True)
            if complete:
                write_marker(env, model=model_id)

    return fetch
