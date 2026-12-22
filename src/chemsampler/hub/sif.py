"""SIF images of Hub models: where they come from, what they hold, how they are fetched.

Ersilia publishes one Singularity image per model and major version in the S3
bucket `models-sif` (`<id>_v<major>.sif`), readable without credentials. An
image is rebuilt in place when its model changes, so its name alone does not say
what it holds: each image is kept with a record beside it (`<image>.json`) of
what was downloaded (S3's ETag, size, sha256) and what is inside (the exact
release tag, the model's folder in the image, whether its output varies).

An image counts as fetched only when both the image and its record are there.
Downloads go to a temporary name and are renamed when complete, so a job that
still reads an older image keeps it open and is not disturbed.
"""

import datetime
import json
import os
import re
import shlex
import shutil
import subprocess
import tempfile
import urllib.error
import urllib.request
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

#: Where the images are published.
BUCKET_URL = "https://models-sif.s3.amazonaws.com"

#: A major version, the only kind an image exists for.
_MAJOR = re.compile(r"v[1-9][0-9]*")

#: Up to where `latest_image` looks: well above the highest there is (v5 in 2026).
_HIGHEST_MAJOR = 9

#: What a download script writes as its result (one row), or `error` alone.
FACTS = ("sha256", "size", "docker", "framework", "consistency")


@dataclass(frozen=True)
class Remote:
    """What S3 says about an image before it is downloaded."""

    etag: str
    size: int


@dataclass(frozen=True)
class Fetched:
    """What fetching one image did: `present`, `downloaded`, `stale` or `failed`."""

    model_id: str
    version: str
    status: str
    detail: str = ""


def check_version(model_id: str, version: str | None) -> str:
    """
    The version, if it is a major version (`v1`).

    Raises
    ------
    ValueError
        Otherwise: images exist per major version only.
    """
    if version is None or not _MAJOR.fullmatch(version):
        raise ValueError(
            f"{model_id}: give its major version, e.g. {model_id}@v1 (got "
            f"{version!r}); models run from SIF images, one per major version"
        )
    return version


def image_name(model_id: str, version: str) -> str:
    """`eos9p57`, `v1` -> `eos9p57_v1.sif`, as in the bucket."""
    return f"{model_id}_{version}.sif"


def image_url(name: str) -> str:
    """Where an image is downloaded from."""
    return f"{BUCKET_URL}/{name}"


def record_path(folder, name: str) -> Path:
    """The record kept beside an image."""
    return Path(folder) / f"{name}.json"


def read_record(folder, name: str) -> dict | None:
    """The image's record, or None unless both the image and its record are there."""
    folder = Path(folder)
    if not (folder / name).is_file():
        return None
    try:
        return json.loads(record_path(folder, name).read_text())
    except (FileNotFoundError, json.JSONDecodeError):
        return None


#: Set in every model's process: the home folder is bound into the image, and
#: packages in `~/.local` would otherwise shadow the image's own.
_RUN_ENV = {"PYTHONNOUSERSITE": "1"}


class ImageFolder:
    """
    A folder of images on this machine. `ClusterImages` (in `chemsampler.hpc`)
    is the same for a cluster's folder, read and written over ssh.
    """

    def __init__(self, folder):
        self.folder = Path(folder).absolute()

    @property
    def where(self) -> str:
        """The folder, as the machine that runs the models sees it."""
        return str(self.folder)

    def records(self, names) -> dict[str, dict]:
        """The record of each image of `names` that is here with its record."""
        found = {name: read_record(self.folder, name) for name in names}
        return {name: record for name, record in found.items() if record is not None}

    def save(self, name: str, record: dict) -> None:
        self.folder.mkdir(parents=True, exist_ok=True)
        _write_record(self.folder, name, record)

    def listing(self) -> dict[str, dict]:
        """Every image here with its record, by file name."""
        if not self.folder.is_dir():
            return {}
        return self.records(sorted(p.name for p in self.folder.glob("*.sif")))

    def delete(self, name: str) -> None:
        """Delete an image and its record (a record first: a half delete is no image)."""
        record_path(self.folder, name).unlink(missing_ok=True)
        (self.folder / name).unlink(missing_ok=True)


def find_images(versions: dict, images, hint: str) -> dict[str, dict]:
    """
    The record of each model's image, by model id.

    Parameters
    ----------
    versions : dict
        Each Hub model's major version, by model id.
    images : ImageFolder, ClusterImages, str or Path
        Where the images are (a path: a folder on this machine).
    hint : str
        The fetch command that gets the missing ones, e.g. `chemsampler fetch --local`.

    Raises
    ------
    ValueError
        Naming every model whose image (or its record) is not there.
    """
    if isinstance(images, (str, Path)):
        images = ImageFolder(images)
    names = {m: image_name(m, v) for m, v in versions.items()}
    records = images.records(list(names.values())) if names else {}
    missing = [f"{m} {versions[m]}" for m, name in names.items() if name not in records]
    if missing:
        raise ValueError(
            f"no image in {images.where} for {', '.join(missing)}: run `{hint}`"
        )
    return {m: records[name] for m, name in names.items()}


def run_argv(image: str, framework: str, folder: str, output: str, env=None) -> list:
    """
    The command that runs a model's image on `folder/input.csv`, writing
    `folder/<output>`: `singularity exec --cleanenv`, so nothing of the caller's
    environment (a conda env, PYTHONPATH) reaches the model, with `folder` bound
    in. Paths are as the machine that runs it sees them; `env` adds variables.
    """
    variables = ",".join(f"{k}={v}" for k, v in {**_RUN_ENV, **(env or {})}.items())
    return [
        "singularity",
        "exec",
        "--cleanenv",
        "--bind",
        folder,
        "--env",
        variables,
        image,
        "bash",
        f"{framework}/run.sh",
        framework,
        f"{folder}/input.csv",
        f"{folder}/{output}",
    ]


def remote(name: str, timeout: float = 30) -> Remote | None:
    """
    The image's ETag and size in the bucket, or None if it has no such image.

    Without permission to list the bucket, S3 answers 403 (not 404) for a
    missing key, so both mean "no image".

    Raises
    ------
    RuntimeError
        If the bucket cannot be reached.
    """
    request = urllib.request.Request(image_url(name), method="HEAD")
    try:
        with urllib.request.urlopen(request, timeout=timeout) as response:
            etag = response.headers.get("ETag", "").strip('"')
            return Remote(etag=etag, size=int(response.headers["Content-Length"]))
    except urllib.error.HTTPError as e:
        if e.code in (403, 404):
            return None
        raise RuntimeError(f"{image_url(name)}: HTTP {e.code}") from e
    except (urllib.error.URLError, TimeoutError) as e:
        raise RuntimeError(f"cannot reach {BUCKET_URL}: {e}") from e


def latest_image(model_id: str) -> tuple[str, int] | None:
    """
    The newest major version a model has an image for, and its size in bytes; None
    if it has none. The versions are tried one by one: the bucket cannot be listed.
    """
    for major in range(_HIGHEST_MAJOR, 0, -1):
        found = remote(image_name(model_id, f"v{major}"))
        if found is not None:
            return f"v{major}", found.size
    return None


def download_script(model_id: str, name: str, folder: str, size: int) -> str:
    """
    The body of the shell script that downloads one image into `folder` (as the
    machine that runs it sees it) and writes what it found to
    `output.partial.csv`. It never fails as a process: a problem is written as
    the result's `error`, so one image cannot stop the others.
    """
    q = shlex.quote
    image = f"{folder.rstrip('/')}/{name}"
    partial = image[: -len(".sif")] + ".partial.sif"
    # the model's folder in the image and its Output Consistency, read inside it
    inspect = (
        "import glob, json, sys\n"
        "found = glob.glob('/opt/ersilia/bundles/%s/*/model/framework' % sys.argv[1])\n"
        "if len(found) != 1:\n"
        "    sys.exit('expected one model folder in the image, found %d' % len(found))\n"
        "info = found[0][: -len('/model/framework')] + '/information.json'\n"
        "card = json.load(open(info)).get('card', {})\n"
        "print(found[0] + ',' + str(card.get('Output Consistency', '')))\n"
    )
    return f"""\
fail() {{ rm -f {q(partial)}; printf 'error\\n"%s"\\n' "$1" > output.partial.csv; mv output.partial.csv output.csv; exit 0; }}
command -v singularity >/dev/null || fail "singularity is not installed here"
mkdir -p {q(folder)} || fail "cannot create {folder}"
curl -fsS --retry 3 --retry-delay 5 -o {q(partial)} {q(image_url(name))} \\
  || fail "download of {image_url(name)} failed"
size=$(stat -c %s {q(partial)})
[ "$size" = {size} ] || fail "downloaded $size bytes, expected {size}"
sha=$(sha256sum {q(partial)} | cut -d' ' -f1) || fail "sha256sum failed"
docker=$(singularity inspect --labels {q(partial)} | sed -n 's/^.*deffile.from: *//p' | head -n 1)
info=$(singularity exec --cleanenv {q(partial)} python - {q(model_id)} 2>&1 <<'PY'
{inspect}PY
) || fail "reading the image failed: $info"
mv {q(partial)} {q(image)} || fail "cannot move the image into place"
printf '{",".join(FACTS)}\\n%s,%s,%s,%s\\n' "$sha" "$size" "$docker" "$info" > output.partial.csv
"""


def run_here(model_id: str, body: str) -> pd.DataFrame:
    """Run a download script on this machine, in a folder of its own; its result."""
    if shutil.which("singularity") is None:
        raise RuntimeError(
            "singularity is not installed on this machine (Apptainer provides it)"
        )
    with tempfile.TemporaryDirectory(prefix="chemsampler-fetch-") as tmp:
        script = Path(tmp) / "job.sh"
        script.write_text(
            "#!/bin/bash\nset -uo pipefail\nrm -f output.csv output.partial.csv\n"
            + body
            + "mv output.partial.csv output.csv\n"
        )
        ran = subprocess.run(
            ["bash", str(script)], cwd=tmp, capture_output=True, text=True, check=False
        )
        output = Path(tmp) / "output.csv"
        if not output.is_file():
            raise RuntimeError(
                f"{model_id}: the download script failed (exit {ran.returncode}): "
                f"{ran.stderr[-400:]}"
            )
        return pd.read_csv(output, dtype=str, keep_default_na=False)


def _record(model_id, version, name, found: Remote, facts: dict) -> dict:
    docker = facts["docker"]
    return {
        "model": model_id,
        "version": version,
        "image": name,
        "url": image_url(name),
        "etag": found.etag,
        "size": int(facts["size"]),
        "sha256": facts["sha256"],
        "docker": docker,
        "tag": docker.rpartition(":")[2] if ":" in docker else "",
        "framework": facts["framework"],
        "consistency": facts["consistency"],
        "fetched": datetime.datetime.now(datetime.timezone.utc).isoformat(
            timespec="seconds"
        ),
    }


def _write_record(folder, name: str, record: dict) -> None:
    path = record_path(folder, name)
    partial = path.with_suffix(".partial")
    partial.write_text(json.dumps(record, indent=2) + "\n")
    os.replace(partial, path)


def _plan(settled, sizes: list[int]) -> str:
    """'9 already there, 1 to download (0.4 GB)', before the downloads start."""
    states = [r.status for r in settled]
    parts = [f"{states.count('present') + states.count('stale')} already there"]
    if "stale" in states:
        parts[0] += f" ({states.count('stale')} rebuilt since)"
    parts.append(f"{len(sizes)} to download")
    if sizes:
        parts[-1] += f" ({sum(sizes) / 1e9:.2f} GB)"
    if "failed" in states:
        parts.append(f"{states.count('failed')} not available")
    return ", ".join(parts)


def fetch_images(
    versions: dict,
    images,
    *,
    run=run_here,
    map_=map,
    force: bool = False,
    tell=None,
) -> list[Fetched]:
    """
    Fetch the images of these models into `images`, unless already there.

    Parameters
    ----------
    versions : dict
        Model id -> major version (`v1`).
    images : ImageFolder, ClusterImages, str or Path
        The images' folder: here (a path) or a cluster's.
    run : callable, optional
        `run(model_id, script_body)` -> the script's result table: here
        (`run_here`) or as a cluster job.
    map_ : callable, optional
        How the downloads are run together (a cluster's executor runs them side
        by side).
    force : bool, optional
        Download again an image the bucket has rebuilt since it was fetched.
    tell : callable, optional
        Called once with a line saying what is there and what will be
        downloaded, before any download.

    Returns
    -------
    list[Fetched]
        One per model, in order.
    """
    if isinstance(images, (str, Path)):
        images = ImageFolder(images)
    there = images.where  # the script runs in a folder of its own: a whole path
    names = {m: image_name(m, check_version(m, v)) for m, v in versions.items()}
    known = images.records(list(names.values()))
    results, todo = {}, []
    for model_id, version in versions.items():
        name = names[model_id]
        try:
            found = remote(name)
        except RuntimeError as e:
            results[model_id] = Fetched(model_id, version, "failed", str(e))
            continue
        if found is None:
            results[model_id] = Fetched(
                model_id, version, "failed", f"no image {name} in models-sif"
            )
            continue
        record = known.get(name)
        if record is not None and record.get("etag") == found.etag:
            results[model_id] = Fetched(model_id, version, "present", record["tag"])
        elif record is not None and not force:
            results[model_id] = Fetched(
                model_id,
                version,
                "stale",
                "models-sif has a newer image; `fetch -f` replaces it",
            )
        else:
            todo.append((model_id, version, name, found))
    if tell is not None:
        tell(_plan(results.values(), [found.size for *_, found in todo]))

    def download(item) -> Fetched:
        model_id, version, name, found = item
        try:
            table = run(model_id, download_script(model_id, name, there, found.size))
        except RuntimeError as e:
            return Fetched(model_id, version, "failed", str(e))
        row = table.iloc[0].to_dict()
        if "error" in row:
            return Fetched(model_id, version, "failed", row["error"])
        record = _record(model_id, version, name, found, row)
        try:
            images.save(name, record)
        except (OSError, RuntimeError) as e:
            return Fetched(model_id, version, "failed", f"cannot save its record: {e}")
        return Fetched(model_id, version, "downloaded", record["tag"])

    for fetched in map_(download, todo):
        results[fetched.model_id] = fetched
    return [results[m] for m in versions]
