"""Load and validate chemsampler's inputs: similarity, generators and annotators."""

import csv
import datetime
import math
from dataclasses import dataclass, field
from pathlib import Path

from .. import store
from ..hub.catalog import validate_models
from ..models.annotator import RDKIT_ANNOTATORS
from ..models.generator import GeneratorPool, HubGenerator
from ..models.hub_annotator import HubAnnotator
from ..models.similarity import HubSimilarity
from ..models.spec import AnnotatorSpec
from ..project import OLD_KEYS, PROJECT_FILE, Project, find_project, old_keys_error
from ..utils.jsonfile import is_list_of, is_text, read_object
from ..utils.logging import logger
from .schema import (
    NO_WEIGHT,
    OPTIONAL_FIELDS,
    REQUIRED_FIELDS,
    SOURCES,
    AnnotatorRow,
    check_header,
    check_major,
    parse_annotator,
)

#: The three model lists. Each comes from its argument (a CSV file), a key of the config
#: file, or a CSV of the same name in the `path_to_models` folder (or, failing
#: all of those, in the working directory). similarity.csv and generators.csv
#: have the columns `model,version`; annotators.csv those of `schema.REQUIRED_FIELDS`.
INPUT_NAMES = ("similarity", "generators", "annotators")
#: The seeds: `smiles.csv`, found the same way, with a single column `smiles`.
SEED_NAME = "smiles"
PATH_KEYS = ("path_to_models", "path_to_runs")
CONFIG_KEYS = (*PATH_KEYS, *INPUT_NAMES)


@dataclass(frozen=True)
class FetchPlan:
    """The Hub models the inputs name, at their major versions: what `fetch` gets."""

    model_ids: tuple[str, ...]
    versions: dict = field(default_factory=dict)
    #: The RDKit annotators the inputs list (`mw`, `qed`, `tanimoto`); nothing
    #: to fetch for them.
    rdkit_annotators: tuple[str, ...] = ()


@dataclass(frozen=True)
class Inputs:
    """Everything `hill_climb` needs from the user, validated and built."""

    generators: GeneratorPool | None
    similarity: list[HubSimilarity]
    annotators: list[AnnotatorSpec]
    runs_dir: str | None
    seeds: tuple[str, ...] = ()
    #: Each Hub model's major version (`v1`), as the inputs list it.
    versions: dict = field(default_factory=dict)

    def describe(self) -> dict:
        """What was resolved, to save next to a run's results."""

        def model(model_id):
            return {"model": model_id, "version": self.versions.get(model_id)}

        return {
            "similarity": ([model(s.model_id) for s in self.similarity] or None),
            "generators": (
                None
                if self.generators is None
                else [model(g.model_id) for g in self.generators.generators]
            ),
            "annotators": [
                {
                    "model": spec.annotator_id,
                    "version": self.versions.get(spec.annotator_id),
                    "cutoff": _recorded_cutoff(spec.cutoff),
                    "direction": spec.direction,
                    "priority": spec.priority,
                }
                for spec in self.annotators
            ],
        }

    def new_run_dir(self) -> Path | None:
        """A fresh, dated folder under `runs/` for one run's results."""
        if self.runs_dir is None:
            return None
        # Local time: the folder name is read by whoever started the run.
        stamp = datetime.datetime.now().astimezone().strftime("%Y-%m-%d_%H-%M-%S")
        folder = Path(self.runs_dir) / stamp
        suffix = 2
        while folder.exists():
            folder = Path(self.runs_dir) / f"{stamp}_{suffix}"
            suffix += 1
        return folder


def load_inputs(
    config: str | None = None,
    path_to_models: str | None = None,
    *,
    similarity: str | None = None,
    generators: str | None = None,
    annotators: str | None = None,
) -> Inputs:
    """
    Load the inputs and check them against the catalog of Ersilia Hub models.

    Annotators are required, and so is at least one of similarity and
    generators. Each input comes from the first of these that has it: its own
    CSV file (`similarity`, `generators`, `annotators`); the config file's key of
    that name, or `<path_to_models>/<name>.csv` (both is an error); `<name>.csv`
    in the working directory, which is looked at only when no folder is named.

    Every Hub model is listed with its major version (`v1`). Its image is not
    looked for here: where it is depends on where the run goes (see
    `chemsampler.hub.sif.find_images`).

    Parameters
    ----------
    config : str, optional
        JSON file with the keys `path_to_models`, `path_to_runs`, `similarity`,
        `generators` and `annotators`. Relative paths in it are resolved against
        the file's folder.
    path_to_models : str, optional
        Folder with `similarity.csv`, `generators.csv` and `annotators.csv`.
        Overrides the config file's key.
    similarity, generators, annotators : str, optional
        CSV files with that input, each with its own header (see the README).

    Notes
    -----
    Inside a project (a folder with `chemsampler.json`, here or in a parent) and
    with no `config`, the project's marker file is the config.

    Returns
    -------
    Inputs
        The generator pool and the similarity model (each `None` if not given),
        the annotators, the runs folder, the seeds from `smiles.csv` (none
        without one) and each Hub model's version.

    Raises
    ------
    ValueError
        If annotators, or both similarity and generators, are missing; an input
        is given twice or malformed; a Hub model has no major version;
        `smiles.csv` holds no molecule, one RDKit cannot parse, or one molecule
        twice; or a model is not in the catalog with the label its role needs.
    """
    files = {
        "similarity": similarity,
        "generators": generators,
        "annotators": annotators,
    }
    loaded = _load(INPUT_NAMES, config, path_to_models, files)
    return Inputs(
        generators=loaded["generators"],
        similarity=loaded["similarity"],
        annotators=loaded["annotators"],
        runs_dir=loaded["runs_dir"],
        seeds=loaded["seeds"],
        versions=loaded["versions"],
    )


def load_annotators(
    config: str | None = None,
    path_to_models: str | None = None,
    *,
    annotators: str | None = None,
) -> list[AnnotatorSpec]:
    """
    Load only the annotators, for commands that score without generating.

    Takes the same arguments as `load_inputs` and applies the same rules, but
    reads and checks nothing else.

    Returns
    -------
    list[AnnotatorSpec]
        One spec per annotator, in file order.
    """
    loaded = _load(("annotators",), config, path_to_models, {"annotators": annotators})
    return loaded["annotators"]


def load_seeds(config: str | None = None, path_to_models: str | None = None):
    """
    The seeds in `smiles.csv`, found as `load_inputs` finds it.

    Parameters
    ----------
    config, path_to_models : str, optional
        As in `load_inputs`.

    Returns
    -------
    tuple[str, ...]
        The seeds' SMILES in file order; empty when there is no `smiles.csv`.

    Raises
    ------
    ValueError
        If `smiles.csv` holds no molecule, one RDKit cannot parse, or the same
        molecule twice.
    """
    return _read_seed(_locations(config, path_to_models))


def load_annotator(source: str, model: str, version: str | None = None):
    """
    Build and check one annotator, to score a molecule against a single model.

    An Ersilia model needs its major version and the catalog label of an
    annotator; an rdkit one needs nothing: chemsampler computes it itself.

    Parameters
    ----------
    source : {"ersilia", "rdkit"}
        Where the annotator comes from.
    model : str
        An Ersilia Hub model id, or an in-house name ("mw", "qed", "tanimoto").
    version : str, optional
        The Hub model's major version (e.g. "v1"); none for rdkit.

    Returns
    -------
    MolecularWeightAnnotator, QEDAnnotator, TanimotoAnnotator or HubAnnotator
        An object with a `score(smiles_list)` method.
    """
    if source == "ersilia":
        check_major("--model", model, version)
        validate_models(annotators=[model])
    return build_annotator(source, model, version=version)


def build_annotator(
    source: str,
    model: str,
    column: str | None = None,
    version: str | None = None,
):
    """
    Build an annotator from its source and model name.

    Parameters
    ----------
    source : {"ersilia", "rdkit"}
        Where the annotator comes from.
    model : str
        An Ersilia Hub model id for "ersilia", or an in-house name for "rdkit"
        ("mw", "qed", "tanimoto").
    column : str, optional
        Output column to score on, for Ersilia models with several numeric
        outputs. Not used by rdkit annotators.
    version : str, optional
        The Hub model's major version (e.g. "v1"), required for "ersilia".

    Returns
    -------
    MolecularWeightAnnotator, QEDAnnotator, TanimotoAnnotator or HubAnnotator
        An object with a `score(smiles_list)` method; a TanimotoAnnotator still
        needs its seed (`against`).

    Raises
    ------
    ValueError
        If `source` is unknown, or `model` is not an in-house annotator when
        `source` is "rdkit".
    """
    if source == "rdkit":
        if model not in RDKIT_ANNOTATORS:
            raise ValueError(
                f"unknown rdkit model {model!r}; choose from {sorted(RDKIT_ANNOTATORS)}"
            )
        return RDKIT_ANNOTATORS[model]()
    if source == "ersilia":
        return HubAnnotator(model, check_major(model, model, version), column=column)
    raise ValueError(f"source must be one of {list(SOURCES)}, got {source!r}")


# --- reading ----------------------------------------------------------------------


def _read_config(path: Path) -> dict:
    """Read and type-check a config file."""
    data = read_object(path, expected=f" with keys {list(CONFIG_KEYS)}")
    if set(OLD_KEYS) & set(data):
        raise old_keys_error(path, data)
    unknown = sorted(set(data) - set(CONFIG_KEYS))
    if unknown:
        raise ValueError(
            f"{path}: unknown key(s) {unknown}; allowed: {list(CONFIG_KEYS)}"
        )
    for key in PATH_KEYS:
        if key in data and not is_text(data[key]):
            raise ValueError(f"{path}: '{key}' must be a path (text)")
    for key in ("similarity", "generators"):
        if key in data and not is_list_of(data[key], dict):
            raise ValueError(
                f"{path}: '{key}' must be a list of objects with 'model' and 'version'"
            )
    if "annotators" in data and not is_list_of(data["annotators"], dict):
        raise ValueError(f"{path}: 'annotators' must be a list of objects")
    return data


#: The columns of similarity.csv and generators.csv.
MODEL_COLUMNS = ("model", "version")


def _unique_models(pairs: list[tuple[str, str | None]], where: str) -> list[tuple]:
    """Strip the (model, version) pairs; at least one, all versioned, no repeats."""
    pairs = [(m.strip(), (v or "").strip() or None) for m, v in pairs]
    if not pairs:
        raise ValueError(f"{where}: at least one model is required")
    for number, (model, version) in enumerate(pairs, start=1):
        if not model:
            raise ValueError(f"{where} row {number}: empty model id")
        check_major(f"{where} row {number}", model, version)
    ids = [m for m, _ in pairs]
    repeated = sorted({i for i in ids if ids.count(i) > 1})
    if repeated:
        raise ValueError(f"{where}: listed more than once: {repeated}")
    return pairs


def _read_models_csv(path: Path, name: str) -> list[tuple]:
    """similarity.csv or generators.csv: `model,version`; blank rows are skipped."""
    with open(path, newline="") as f:
        reader = csv.reader(f)
        header = next(reader, None)
        if [c.strip() for c in header or []] == [name]:
            raise ValueError(
                f"{path.name}: the header is now {','.join(MODEL_COLUMNS)}, one row "
                "per model with its major version (see docs/inputs.md)"
            )
        check_header(path, header, MODEL_COLUMNS)
        order = [c.strip() for c in header]
        pairs = []
        for number, row in enumerate(reader, start=1):
            if not any(cell.strip() for cell in row):
                continue
            if len(row) != len(order):
                raise ValueError(
                    f"{path.name} row {number}: expected {len(order)} values, got "
                    f"{len(row)}"
                )
            cells = dict(zip(order, row))
            pairs.append((cells["model"], cells["version"]))
    return _unique_models(pairs, path.name)


def _inline_models(items, name: str) -> list[tuple]:
    """A config file's list of {"model": ..., "version": ...} objects."""
    if not is_list_of(items, dict):
        raise ValueError(
            f"config file '{name}': give a list of objects with 'model' and "
            "'version' (see docs/inputs.md)"
        )
    for item in items:
        extra = sorted(set(item) - set(MODEL_COLUMNS))
        if extra or not is_text(item.get("model")):
            raise ValueError(
                f"config file '{name}': each entry needs 'model' (and 'version'), "
                f"nothing else; got {sorted(item)}"
            )
    return _unique_models(
        [(item["model"], item.get("version")) for item in items], name
    )


def _read_seed_csv(path: Path) -> tuple[str, ...]:
    """The SMILES of a `smiles.csv`, in order; blank rows are skipped."""
    from rdkit import Chem

    with open(path, newline="") as f:
        reader = csv.reader(f)
        check_header(path, next(reader, None), [SEED_NAME])
        rows = [row for row in reader if any(cell.strip() for cell in row)]
    if not rows:
        raise ValueError(
            f"{path.name} has no molecule: list the seeds under the header, one "
            "SMILES per row"
        )
    seeds, rows_of = [], {}
    for number, row in enumerate(rows, start=1):
        if len(row) != 1:
            raise ValueError(
                f"{path.name} row {number}: expected one value, got {len(row)}"
            )
        smiles = row[0].strip()
        # RDKit would read "CCO CCN" as CCO, the rest being a name
        spaced = any(c.isspace() for c in smiles)
        mol = None if spaced else Chem.MolFromSmiles(smiles)
        if mol is None:
            raise ValueError(
                f"{path.name} row {number}: RDKit cannot read the SMILES {smiles!r}"
            )
        same = rows_of.setdefault(Chem.MolToSmiles(mol), [])
        same.append(number)
        if len(same) > 1:
            raise ValueError(
                f"{path.name}: rows {same[0]} and {number} are the same molecule"
            )
        seeds.append(smiles)
    return tuple(seeds)


def _read_annotators_csv(path: Path) -> list[AnnotatorRow]:
    with open(path, newline="") as f:
        reader = csv.DictReader(f)
        if "version" not in [c.strip() for c in reader.fieldnames or []]:
            raise ValueError(
                f"{path.name}: the header now needs a version column (a Hub "
                "model's release tag; empty for rdkit), see docs/inputs.md"
            )
        if "weight" in [c.strip() for c in reader.fieldnames]:
            raise ValueError(f"{path.name}: {NO_WEIGHT}")
        check_header(path, reader.fieldnames, REQUIRED_FIELDS, OPTIONAL_FIELDS)
        reader.fieldnames = [c.strip() for c in reader.fieldnames]
        rows = []
        for number, raw in enumerate(reader, start=1):
            if raw.get(None):
                raise ValueError(
                    f"{path.name} row {number}: more values than header columns"
                )
            row = {k: v for k, v in raw.items() if k is not None}
            if not any((v or "").strip() for v in row.values()):
                continue
            rows.append(parse_annotator(row, f"{path.name} row {number}"))
    return rows


def _find_source(name, flag, data, models_path, read_csv, read_inline, required):
    """
    The contents of one input, from the first place that has it.

    In order: its flag; the config file's inline key, or its CSV in the
    `path_to_models` folder (both is an error); its CSV in the working directory,
    only when no folder was named. Returns None for an optional input nobody has.
    """
    if flag is not None:
        return read_csv(Path(flag).expanduser())
    csv_path = models_path / f"{name}.csv" if models_path is not None else None
    has_csv = csv_path is not None and csv_path.is_file()
    if name in data and has_csv:
        raise ValueError(
            f"{name} is given twice: in the config file and in {csv_path}; use one"
        )
    if name in data:
        return read_inline(data[name])
    if has_csv:
        return read_csv(csv_path)
    if models_path is None:
        in_cwd = Path.cwd() / f"{name}.csv"
        if in_cwd.is_file():
            logger.info(f"Using {name}.csv from the working directory")
            return read_csv(in_cwd)
    if not required:
        return None
    if models_path is not None:
        raise ValueError(f"{name} is required: write {csv_path}")
    raise ValueError(
        f"{name} is required: pass {name}= a CSV file, add the key '{name}' to the "
        f"config file, name a folder with {name}.csv in path_to_models=, or have "
        f"{name}.csv in the working directory"
    )


def _annotator_rows(items: list[dict]) -> list[AnnotatorRow]:
    if not items:
        raise ValueError("annotators: at least one annotator is required")
    return [
        parse_annotator(item, f"config file annotators[{i}]")
        for i, item in enumerate(items)
    ]


#: The `Project` attribute that holds each folder, for configs that are project markers.
_PROJECT_FOLDER = {"path_to_models": "input", "path_to_runs": "runs"}


@dataclass(frozen=True)
class _Locations:
    """The config contents and the folders, flags taking precedence over the config."""

    data: dict
    models: Path | None
    runs: Path | None
    root: Path | None  # the project root, when the config is a project marker


def _locations(config, path_to_models) -> _Locations:
    """
    Read the config and settle the folders.

    With no config given, the marker file of the project the working directory is
    in (if any) is the config. A project's marker, found or given, gets the
    project's defaults for the folders it does not name. Relative paths in a
    config resolve against the config file.
    """
    root = project = None
    if config is None:
        found = find_project()
        if found is not None:
            config = found / PROJECT_FILE
    # a project's marker, found or given, gets the project's default folders
    if config is not None and Path(config).name == PROJECT_FILE:
        root = Path(config).resolve().parent
        project = Project.load(root)
    data, base = {}, Path.cwd()
    if config is not None:
        config_path = Path(config)
        data = _read_config(config_path)
        base = config_path.resolve().parent

    def folder(flag, key):
        if flag is not None:
            return Path(flag).expanduser()
        if key in data:
            path = Path(data[key]).expanduser()
            return path if path.is_absolute() else base / path
        if project is not None:
            return getattr(project, _PROJECT_FOLDER[key])
        return None

    inputs = folder(path_to_models, "path_to_models")
    runs = folder(None, "path_to_runs")
    if root is not None:
        _check_own_folders(root, (inputs, runs))
    return _Locations(data, inputs, runs, root)


def _check_own_folders(root: Path, folders) -> None:
    """
    A project's inputs and results must not be another project's.

    The marker records absolute paths, so a copied project still names the
    original's folders and would read its inputs and write into its runs.
    """
    for path in folders:
        owner = None if path is None else find_project(path)
        if owner is not None and owner != root:
            raise ValueError(
                f"{root / PROJECT_FILE} points at the folders of another project "
                f"({owner}): was it copied or moved? Fix the paths in it"
            )


# --- loading ----------------------------------------------------------------------


def _read_inputs(names, loc: _Locations, files):
    """Read the named inputs and check them without looking at the Hub or the disk."""
    if loc.models is not None and not loc.models.is_dir():
        raise ValueError(f"the input folder {loc.models} does not exist")

    versions, listed_in = {}, {}

    def note_version(model, version, where):
        if versions.setdefault(model, version) != version:
            raise ValueError(
                f"{model} is listed with two versions: {versions[model]} "
                f"({listed_in[model]}) and {version} ({where})"
            )
        listed_in.setdefault(model, where)

    def ids(name):
        pairs = _find_source(
            name,
            files.get(name),
            loc.data,
            loc.models,
            lambda p: _read_models_csv(p, name),
            lambda items: _inline_models(items, name),
            required=False,
        )
        if pairs is None:
            return None
        for model, version in pairs:
            note_version(model, version, name)
        return [model for model, _ in pairs]

    generators = similarity = None
    if "generators" in names:
        generators = ids("generators")
    if "similarity" in names:
        similarity = ids("similarity")
    if "generators" in names and generators is None and similarity is None:
        if loc.models is not None:
            raise ValueError(
                "give at least one of similarity and generators: write "
                f"{loc.models / 'similarity.csv'} or {loc.models / 'generators.csv'}"
            )
        raise ValueError(
            "give at least one of similarity and generators: pass similarity= or "
            "generators= a CSV file, add the key to the config file, name a folder "
            "with similarity.csv or generators.csv in path_to_models=, or have one "
            "in the working directory"
        )
    rows = _find_source(
        "annotators",
        files.get("annotators"),
        loc.data,
        loc.models,
        _read_annotators_csv,
        _annotator_rows,
        required=True,
    )
    _check_annotator_rows(rows)
    for row in rows:
        if row.source == "ersilia":
            note_version(row.model, row.version, "annotators")
    return generators, similarity, rows, versions


def _read_seed(loc: _Locations) -> tuple[str, ...]:
    """The seeds from `smiles.csv`, or none when there is none."""
    # a config file holds no seed, so there is nothing inline to read
    seeds = _find_source(
        SEED_NAME, None, {}, loc.models, _read_seed_csv, None, required=False
    )
    return seeds or ()


def _load(names, config, path_to_models, files) -> dict:
    """Read, validate and build the named inputs: file contents, then the catalog."""
    loc = _locations(config, path_to_models)
    generators, similarity, rows, versions = _read_inputs(names, loc, files)
    seeds = _read_seed(loc) if "generators" in names else ()

    validate_models(
        generators=generators or [],
        similarity=similarity or [],
        annotators=[row.model for row in rows if row.source == "ersilia"],
    )
    loaded = {
        "runs_dir": _as_text(loc.runs),
        "seeds": seeds,
        "versions": versions,
        "annotators": [_to_spec(row) for row in rows],
        "generators": None,
        "similarity": [],
    }
    if generators is not None:
        loaded["generators"] = GeneratorPool(
            [HubGenerator(i, versions[i]) for i in generators]
        )
    if similarity is not None:
        loaded["similarity"] = [HubSimilarity(i, versions[i]) for i in similarity]
    return loaded


def locate_models(config: str | None = None) -> tuple[Path, Path]:
    """
    The store's clone and environment folders, which `catalog` still lists.

    Kept until `catalog`, `store` and `remove` work on images; models no longer
    run from them.
    """
    shared = store.resolve()
    return shared.models, shared.envs


def store_folders(config: str | None = None) -> tuple[Path, Path, Path]:
    """The store's clones, environments and logs: what `remove` still deletes."""
    shared = store.resolve()
    return shared.models, shared.envs, shared.logs


def plan_fetch(
    config: str | None = None,
    path_to_models: str | None = None,
    *,
    similarity: str | None = None,
    generators: str | None = None,
    annotators: str | None = None,
) -> FetchPlan:
    """
    List the Hub models the inputs need, each at its major version.

    Reads and checks the inputs like `load_inputs` does. Models that appear in
    several inputs are listed once. The RDKit annotators need nothing fetched.

    Raises
    ------
    ValueError
        If the inputs are invalid.
    """
    loc = _locations(config, path_to_models)
    files = {
        "similarity": similarity,
        "generators": generators,
        "annotators": annotators,
    }
    generators_ids, similarity_ids, rows, versions = _read_inputs(
        INPUT_NAMES, loc, files
    )
    ersilia_annotators = [row.model for row in rows if row.source == "ersilia"]
    validate_models(
        generators=generators_ids or [],
        similarity=similarity_ids or [],
        annotators=ersilia_annotators,
    )
    wanted = [*(generators_ids or []), *(similarity_ids or []), *ersilia_annotators]
    return FetchPlan(
        model_ids=tuple(dict.fromkeys(wanted)),
        rdkit_annotators=tuple(row.model for row in rows if row.source == "rdkit"),
        versions=versions,
    )


def _check_annotator_rows(rows: list[AnnotatorRow]) -> None:
    models = [row.model for row in rows]
    repeated = sorted({m for m in models if models.count(m) > 1})
    if repeated:
        raise ValueError(f"annotators: listed more than once: {repeated}")
    primaries = [row.model for row in rows if row.priority == "primary"]
    if not primaries:
        raise ValueError(
            "annotators: a primary annotator is required; guard-rails are not optimized"
        )
    if len(primaries) > 1:
        raise ValueError(
            f"annotators: one primary annotator only, got {len(primaries)} "
            f"({', '.join(primaries)}): make the others guard-rails"
        )


def _as_text(path: Path | None) -> str | None:
    return None if path is None else str(path)


def _recorded_cutoff(cutoff):
    """A cutoff as JSON can hold it: a range as a list, no cutoff (NaN) as null."""
    if isinstance(cutoff, tuple):
        return list(cutoff)
    return None if math.isnan(cutoff) else cutoff


def _to_spec(row: AnnotatorRow):
    return AnnotatorSpec(
        annotator_id=row.model,
        annotator=build_annotator(row.source, row.model, row.column, row.version),
        cutoff=row.cutoff,
        direction=row.direction,
        priority=row.priority,
    )
