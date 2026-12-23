import contextlib
import logging
import math
import re
import shutil
import sys
import tempfile
from pathlib import Path

import click

from ...models.spec import has_cutoff
from ..create_cli import chemsampler_cli
from ..options import (
    check_smiles,
    mode_options,
    project_option,
    quiet_logs,
    resolve_mode,
)


@chemsampler_cli.command(
    "annotate",
    short_help="Score your seeds, or any molecule, with the project's annotators; "
    "nothing is generated.",
)
@project_option
@click.option(
    "--smiles",
    default=None,
    help="One molecule to score (default: the seeds in input/seeds.csv).",
)
@click.option(
    "--model",
    "model_id",
    default=None,
    help="Score with this one model instead: mw, qed, tanimoto or a Hub ID@v1. With "
    "--smiles it needs no project (but for tanimoto).",
)
@mode_options
def annotate_cmd(
    path: str | None,
    smiles: str | None,
    model_id: str | None,
    hpc: str | None,
    local: bool,
) -> None:
    """
    Score your seeds, or any molecule, with the project's annotators; nothing is
    generated. mw, qed and tanimoto are always computed on this machine.
    """
    from ...config import load_annotators, load_seeds
    from ...models.annotator import NEEDS_SEED
    from ...optimize import annotate, tanimotos_of
    from ...project import PROJECT_FILE, locate_project
    from ...utils.logging import logger

    logger.set_quiet_mode(True)
    apart = []  # Tanimoto annotators that cannot be scored: no seed
    try:
        if smiles is not None:
            check_smiles("--smiles", smiles)
        with quiet_logs():
            alone = model_id not in (None, "tanimoto") and smiles is not None
            marker = None if alone else str(locate_project(path) / PROJECT_FILE)
            seeds = [] if alone else list(load_seeds(marker))
            annotators = (
                load_annotators(marker) if model_id is None else [_single(model_id)]
            )
        molecules = seeds if smiles is None else [smiles]
        if not molecules:
            raise ValueError("give a molecule: --smiles, or seeds in input/seeds.csv")
        if not seeds:
            apart = tanimotos_of(annotators)
            annotators = [s for s in annotators if s not in apart]
            if not annotators:
                raise ValueError(NEEDS_SEED)
        with _where(annotators, hpc, local, model_id), quiet_logs(logging.ERROR):
            table = annotate(molecules, annotators, seeds)
    except (ValueError, RuntimeError, FileNotFoundError) as e:
        click.secho(str(e), fg="red")
        sys.exit(1)
    except KeyboardInterrupt:
        click.secho("\nInterrupted!", fg="yellow")
        sys.exit(1)

    _show(table, annotators, rules=model_id is None)
    for spec in apart:
        click.secho(
            f"{spec.annotator_id} ({_rule(spec)}) needs a seed (input/seeds.csv): "
            "not counted",
            fg="yellow",
        )


def _single(name: str):
    """`--model`: one annotator, with no rule to judge it by."""
    from ...config import load_annotator
    from ...models.annotator import RDKIT_ANNOTATORS
    from ...models.spec import AnnotatorSpec

    model_id, _, version = name.partition("@")
    if model_id in RDKIT_ANNOTATORS:
        annotator = load_annotator("rdkit", model_id)
    elif re.fullmatch(r"eos\d[a-z0-9]{3}", model_id):
        annotator = load_annotator("ersilia", model_id, version or None)
    else:
        raise ValueError(
            f"--model: unknown model {name!r}; give {', '.join(RDKIT_ANNOTATORS)} or "
            "a Hub model with its version (eos4zfy@v1)"
        )
    return AnnotatorSpec(model_id, annotator, float("nan"), "higher")


@contextlib.contextmanager
def _where(annotators, hpc: str | None, local: bool, model_id: str | None):
    """
    Send the Hub models' calls where they run: a cluster, or this machine. RDKit
    annotators alone need neither, so no cluster has to be set up for them.
    """
    from ... import execution
    from ...hub.sif import find_images
    from .run import FETCH_HERE

    versions = {
        spec.annotator_id: spec.annotator.version
        for spec in annotators
        if hasattr(spec.annotator, "version")
    }
    if local and hpc is not None:
        resolve_mode(hpc, local)  # refuses both
    if not versions:
        yield
        return
    hpc = resolve_mode(hpc, local)
    if hpc is None:
        hint = f"{FETCH_HERE} {model_id or ''}".strip()
        find_images(versions, execution.LocalExecutor().images(), hint)
        yield
        return

    from types import SimpleNamespace

    from ...hpc import prepare

    folder = Path(tempfile.mkdtemp(prefix="chemsampler-annotate-"))
    keep = False
    try:
        cluster = prepare(
            hpc,
            SimpleNamespace(versions=versions),
            folder,
            "annotate",
            fetch_ids=model_id or "",
        )
        try:
            with (
                cluster as executor,
                execution.use(executor),
                execution.stage(f"Scoring on the cluster of profile {hpc!r}"),
            ):
                yield
        except RuntimeError:
            keep = True  # the error names the job's files there
            raise
        finally:
            cluster.clean_up()
    finally:
        if not keep:
            shutil.rmtree(folder, ignore_errors=True)


def _show(table, annotators, rules: bool) -> None:
    """One line per molecule; under each annotator's name, what it is asked."""
    primary = next((s for s in annotators if s.priority == "primary"), None)
    guards = [s for s in annotators if s.priority == "guard-rail"]
    judged = rules and primary is not None and has_cutoff(primary)
    rows = table.to_dict("records")
    seeds = any(isinstance(row["seed"], str) for row in rows)
    head = [s.annotator_id for s in annotators]
    asked = [_rule(s) for s in annotators]
    lines = [[_cell(s, row) for s in annotators] for row in rows]
    if judged:
        head, asked = [*head, "cutoff"], [*asked, ""]
        for line, row in zip(lines, rows):
            line.append("met" if row["cutoff_satisfied"] else "not met")
    if guards:
        head, asked = [*head, "guard-rails"], [*asked, ""]
        for line, row in zip(lines, rows):
            line.append(_verdict(row, annotators))
    if seeds:
        head, asked = ["seed", *head], ["", *asked]
        lines = [[row["seed"], *line] for line, row in zip(lines, rows)]
    head, asked = [*head, "smiles"], [*asked, ""]
    lines = [[*line, row["smiles"]] for line, row in zip(lines, rows)]
    cells = [head, *([asked] if rules else []), *lines]
    widths = [max(map(len, column)) for column in zip(*cells)]
    for k, line in enumerate(cells):
        text = "  ".join(c.ljust(w) for c, w in zip(line, widths)).rstrip()
        click.secho(text, bold=k == 0, dim=rules and k == 1)


def _cell(spec, row: dict) -> str:
    """A score, and for the similarity to the seeds, which seed it is about."""
    from ...models.annotator import TanimotoAnnotator

    value = row[spec.annotator_id]
    if math.isnan(value):
        return "not scored"
    if not isinstance(spec.annotator, TanimotoAnnotator):
        return f"{value:.4g}"
    itself = isinstance(row["seed"], str)
    return f"{value:.4g} ({'itself' if itself else row['nearest_seed']})"


def _verdict(row: dict, annotators) -> str:
    from ...optimize import failing_guards

    failing = failing_guards(row, annotators, a_seed=isinstance(row["seed"], str))
    return f"fails {', '.join(failing)}" if failing else "pass"


def _rule(spec) -> str:
    """The cutoff as the user wrote it: '>= 0.5', '<= 3', '250-450', or 'optimized'."""
    if not has_cutoff(spec):
        return f"optimized, {spec.direction}"
    if spec.direction == "range":
        low, high = spec.cutoff
        return f"{low:g}-{high:g}"
    return f"{'>=' if spec.direction == 'higher' else '<='} {spec.cutoff:g}"
