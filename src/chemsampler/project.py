"""A project: one analysis's inputs and results.

The models are not here: they run from SIF images, kept per machine (see
`chemsampler.hub.sif`), so a project holds no machine path but its own folders.
Switching project is `cd`.
"""

import json
from dataclasses import dataclass
from pathlib import Path

from .utils.jsonfile import read_object

#: The marker file. Commands look for it in the working directory and its
#: parents, the way git looks for `.git`, and read it as their config file.
PROJECT_FILE = "chemsampler.json"

#: The folders a project owns, and the key that can move each one. A marker that
#: leaves a key out gets the folder of this name inside the project.
FOLDER_KEYS = {"path_to_input": "input", "path_to_runs": "runs"}

#: Keys of chemsampler 0.1, when models ran from clones and conda environments.
OLD_KEYS = ("path_to_model_repositories", "path_to_envs")

#: A first set of inputs: ibuprofen to start from (PubChem CID 3672, InChIKey
#: HEFNNWSXXWATRW-UHFFFAOYSA-N), two samplers (a library of purchasable compounds
#: and a scaffold-based generator) and an antimalarial score with RDKit guard-rails,
#: each Hub model at its major version. The score has no natural threshold, so the
#: primary has no cutoff.
TEMPLATES = {
    "input.csv": "smiles\nCC(C)CC1=CC=C(C=C1)C(C)C(=O)O\n",
    "samplers.csv": "model,version\neos3pu0,v1\neos633t,v1\n",
    "annotators.csv": (
        "source,model,version,cutoff,direction,priority\n"
        "ersilia,eos4zfy,v1,,higher,primary\n"
        "rdkit,mw,,200-600,range,guard-rail\n"
        "rdkit,qed,,0.4,higher,guard-rail\n"
    ),
}


@dataclass(frozen=True)
class Project:
    """The folders of a project, as its marker file says."""

    root: Path
    input: Path
    runs: Path

    @classmethod
    def load(cls, root) -> "Project":
        """
        Read `root`'s marker file; folders it does not name get their defaults.

        Raises
        ------
        ValueError
            If it names the model folders of chemsampler 0.1.
        """
        root = Path(root)
        data = read_object(root / PROJECT_FILE)
        if set(OLD_KEYS) & set(data):
            raise old_keys_error(root / PROJECT_FILE, data)

        def folder(key, default=None):
            named = data.get(key, default)
            if named is None:
                return None
            value = Path(named).expanduser()
            return value if value.is_absolute() else root / value

        return cls(
            root=root,
            input=folder("path_to_input", FOLDER_KEYS["path_to_input"]),
            runs=folder("path_to_runs", FOLDER_KEYS["path_to_runs"]),
        )


def old_keys_error(path, data) -> ValueError:
    """The error for a config naming the model folders of chemsampler 0.1."""
    keys = ", ".join(k for k in OLD_KEYS if k in data)
    return ValueError(
        f"{path} names {keys}, which chemsampler no longer uses: models now run "
        "from SIF images (`chemsampler fetch ID@v1`). Delete those keys, and give "
        "each Hub model in input/*.csv its major version (v1)"
    )


def find_project(start=None) -> Path | None:
    """The folder holding the marker file, looking from `start` (default: the cwd) upwards."""
    here = Path(start or Path.cwd()).resolve()
    for folder in (here, *here.parents):
        if (folder / PROJECT_FILE).is_file():
            return folder
    return None


def locate_project(path=None) -> Path:
    """
    The project that `path` (default: the working directory) is in.

    Raises
    ------
    ValueError
        If there is no `chemsampler.json` there or in any parent folder.
    """
    root = find_project(path)
    if root is not None:
        return root
    if path is None:
        raise ValueError(
            f"not inside a project (no {PROJECT_FILE} here or above); create one "
            "with `chemsampler init`, or give --path"
        )
    raise ValueError(
        f"{path} is not in a project (no {PROJECT_FILE} there or above); create "
        "one with `chemsampler init`"
    )


def create_project(root, source=None) -> list[str]:
    """
    Create a project in `root`, adding whatever is missing and changing nothing else.

    Writes the marker file, with its folders relative to it so a copied or moved
    project keeps working; the two folders it owns and a template of each input CSV. Anything that
    already exists, including inputs the user has edited, is left untouched, so
    running it again is safe.

    Parameters
    ----------
    root : str or Path
        The project folder.
    source : str or Path, optional
        Another project, or a folder in it, whose input CSVs are copied instead of
        the templates. One it does not have gets its template.

    Returns
    -------
    list[str]
        What was created, as paths relative to `root` (empty if all was there).

    Raises
    ------
    ValueError
        If `source` is not in a project.
    """
    root = Path(root)
    texts = dict(TEMPLATES)
    if source is not None:
        copied = Project.load(locate_project(source)).input
        for name in texts:
            if (copied / name).is_file():
                texts[name] = (copied / name).read_text()
    created = []

    def write_if_absent(path: Path, text: str):
        if not path.exists():
            path.write_text(text)
            created.append(str(path.relative_to(root)))

    marker = dict(FOLDER_KEYS)
    root.mkdir(parents=True, exist_ok=True)
    write_if_absent(root / PROJECT_FILE, json.dumps(marker, indent=2) + "\n")
    project = Project.load(root)
    for folder in (project.input, project.runs):
        if not folder.exists():
            folder.mkdir(parents=True)
            created.append(f"{folder.relative_to(root)}/")
    for name, text in texts.items():
        write_if_absent(project.input / name, text)
    return created
