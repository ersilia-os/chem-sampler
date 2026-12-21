"""Parsing and validation of the annotator inputs, shared by the CSV and JSON files."""

import math
import re
from collections.abc import Mapping, Sequence
from dataclasses import dataclass

from ..models.annotator import RDKIT_ANNOTATORS
from ..models.spec import Cutoff

SOURCES = ("ersilia", "rdkit")
DIRECTIONS = ("higher", "lower", "range")
PRIORITIES = ("primary", "guard-rail")
REQUIRED_FIELDS = ("source", "model", "version", "cutoff", "direction", "priority")
OPTIONAL_FIELDS = ("column",)

#: Said of a `weight` field, which only a mode with several primaries used.
NO_WEIGHT = "weight is no longer used (a run has one primary annotator): remove it"

#: Two numbers joined by a hyphen, so "-5--1" is a range and "-5" is not.
_RANGE = re.compile(r"^\s*(-?\d+(?:\.\d+)?)\s*-\s*(-?\d+(?:\.\d+)?)\s*$")


@dataclass(frozen=True)
class AnnotatorRow:
    """One validated annotator entry, before its annotator object is built."""

    source: str
    model: str
    #: The Hub model's release tag (e.g. "v1.0.0") or "live"; None for rdkit.
    version: str | None
    cutoff: Cutoff
    direction: str
    priority: str
    column: str | None


def check_header(
    path, header: Sequence[str] | None, required: Sequence[str], optional=()
) -> None:
    """Fail unless a CSV header holds every required column and nothing unknown."""
    columns = [c.strip() for c in header or []]
    missing = [c for c in required if c not in columns]
    unknown = [c for c in columns if c not in required and c not in optional]
    duplicated = sorted({c for c in columns if columns.count(c) > 1})
    if missing or unknown or duplicated:
        allowed = list(required) + list(optional)
        raise ValueError(
            f"{path}: bad header {columns}; expected {allowed}"
            + (f" (missing: {missing})" if missing else "")
            + (f" (unknown: {unknown})" if unknown else "")
            + (f" (repeated: {duplicated})" if duplicated else "")
        )


def parse_cutoff(where: str, direction: str, raw) -> Cutoff:
    """
    Turn a cutoff as written in a file into a number or a `(min, max)` pair.

    Parameters
    ----------
    where : str
        Prefix for error messages (the file, row and model).
    direction : {"higher", "lower", "range"}
        The annotator's direction, which decides whether a range is expected.
    raw : int, float or str
        A JSON number, or text: a number ("0.3", "1e-3") or "min-max"
        ("250-450", "-5--1").

    Raises
    ------
    ValueError
        If the cutoff is empty or unreadable, is a range but the direction is not
        "range", is a single number but the direction is "range", or a range's min
        is not lower than its max.
    """
    if (
        raw is None
        or isinstance(raw, bool)
        or (isinstance(raw, str) and not raw.strip())
    ):
        raise ValueError(
            f"{where}: cutoff is required (write nan for a primary without one, "
            "to optimize it)"
        )

    if isinstance(raw, (int, float)):
        cutoff: Cutoff = float(raw)
    else:
        text = str(raw).strip()
        try:
            cutoff = float(text)
        except ValueError:
            match = _RANGE.match(text)
            if match is None:
                raise ValueError(
                    f"{where}: invalid cutoff {raw!r}; write a number, or "
                    "'min-max' for a range"
                ) from None
            cutoff = (float(match[1]), float(match[2]))

    is_range = isinstance(cutoff, tuple)
    if direction == "range" and not is_range:
        raise ValueError(
            f"{where}: direction is 'range', so cutoff must be written as "
            f"'min-max' (e.g. '250-450'); got {raw!r}. Use direction 'higher' "
            "or 'lower' for a single threshold."
        )
    if is_range and direction != "range":
        raise ValueError(
            f"{where}: cutoff {raw!r} is a range, so direction must be "
            f"'range'; got {direction!r}."
        )
    if is_range and not cutoff[0] < cutoff[1]:
        raise ValueError(f"{where}: in the range {raw!r}, min must be lower than max")
    return cutoff


def _clean(value):
    """Strip text and treat an empty cell as missing."""
    if isinstance(value, str):
        value = value.strip()
        return value or None
    return value


def no_version(where: str, model: str) -> ValueError:
    """The error for a Hub model listed without its version."""
    return ValueError(
        f"{where}: {model} has no version: give its major version, e.g. v1 (the "
        "SIF image it runs from)"
    )


#: A major version, the only kind a model's SIF image exists for.
_MAJOR = re.compile(r"v[1-9][0-9]*")


def check_major(where: str, model: str, version: str | None) -> str:
    """
    The version of a Hub model, if it is a major version (`v1`).

    Raises
    ------
    ValueError
        If it is missing, or a full release tag, `live` or anything else.
    """
    if version is None:
        raise no_version(where, model)
    if not _MAJOR.fullmatch(version):
        raise ValueError(
            f"{where}: {model} version {version!r}: give its major version, e.g. "
            "v1; models run from SIF images, one per major version, and the exact "
            "release is recorded when the image is fetched"
        )
    return version


def parse_annotator(row: Mapping, where: str) -> AnnotatorRow:
    """
    Validate one annotator entry, from a CSV row or a JSON object.

    Parameters
    ----------
    row : Mapping
        Fields `source`, `model`, `version` (a Hub model's release tag; empty
        for an rdkit one), `cutoff`, `direction` and `priority`, and optionally
        `column`. Empty cells count as missing.
    where : str
        Prefix for error messages, e.g. "annotators.csv row 3".

    Returns
    -------
    AnnotatorRow
        The validated entry.

    Raises
    ------
    ValueError
        On an unknown or missing field, a source/model/direction/priority that is
        not allowed, a Hub model without a version or an rdkit one with one, a
        bad cutoff (see `parse_cutoff`), a range on a primary annotator, no
        cutoff (nan) on a guard-rail, a `weight`, or a column on an rdkit one.
    """
    if "weight" in row:
        raise ValueError(f"{where}: {NO_WEIGHT}")
    allowed = REQUIRED_FIELDS + OPTIONAL_FIELDS
    unknown = sorted(str(k) for k in row if k not in allowed)
    if unknown:
        raise ValueError(
            f"{where}: unknown field(s) {unknown}; allowed: {list(allowed)}"
        )

    values = {name: _clean(row.get(name)) for name in allowed}
    # the version depends on the source, and an empty cutoff gets its own hint below
    missing = [
        n
        for n in REQUIRED_FIELDS
        if n not in ("version", "cutoff") and values[n] is None
    ]
    if missing:
        raise ValueError(f"{where}: missing {missing}")

    source, model = values["source"], str(values["model"])
    direction, priority = values["direction"], values["priority"]
    version = None if values["version"] is None else str(values["version"])
    if source == "ersilia":
        check_major(where, model, version)
    where = f"{where} ({model})"

    if source not in SOURCES:
        raise ValueError(
            f"{where}: source must be one of {list(SOURCES)}, got {source!r}"
        )
    if source == "rdkit":
        if model not in RDKIT_ANNOTATORS:
            raise ValueError(
                f"{where}: unknown rdkit model; choose from {sorted(RDKIT_ANNOTATORS)}"
            )
        if values["column"] is not None:
            raise ValueError(f"{where}: column only applies to ersilia models")
        if version is not None:
            raise ValueError(
                f"{where}: an rdkit annotator has no version (it runs with "
                "chemsampler's own RDKit); leave the column empty"
            )
    if direction not in DIRECTIONS:
        raise ValueError(
            f"{where}: direction must be one of {list(DIRECTIONS)}, got {direction!r}"
        )
    if priority == "secondary":
        raise ValueError(f"{where}: priority 'secondary' is now called 'guard-rail'")
    if priority not in PRIORITIES:
        raise ValueError(
            f"{where}: priority must be one of {list(PRIORITIES)}, got {priority!r}"
        )

    cutoff = parse_cutoff(where, direction, values["cutoff"])
    if direction == "range" and priority != "guard-rail":
        raise ValueError(
            f"{where}: range is only allowed for guard-rails; a primary "
            "annotator is optimized toward a one-sided cutoff."
        )

    if isinstance(cutoff, float) and math.isnan(cutoff) and priority == "guard-rail":
        raise ValueError(
            f"{where}: a guard-rail needs a cutoff; nan (no cutoff) is only for "
            "the primary, which is then simply optimized"
        )

    return AnnotatorRow(
        source=source,
        model=model,
        version=version,
        cutoff=cutoff,
        direction=direction,
        priority=priority,
        column=values["column"],
    )
