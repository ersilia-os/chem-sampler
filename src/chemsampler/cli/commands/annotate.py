import sys

import click

from ...models.spec import has_cutoff
from ..create_cli import chemsampler_cli
from ..options import project_option


@chemsampler_cli.command(
    "annotate", short_help="Score one molecule against the annotators (no generation)."
)
@project_option
@click.option(
    "--source",
    type=click.Choice(["ersilia", "rdkit"]),
    default=None,
    help="With --model: ersilia (a Hub model) or rdkit.",
)
@click.option(
    "--model",
    "model_id",
    default=None,
    help="Score with this one model instead (a Hub ID@v1, or mw / qed / tanimoto).",
)
@click.option("--smiles", required=True, help="SMILES of the molecule to score.")
def annotate_cmd(
    path: str | None,
    source: str | None,
    model_id: str | None,
    smiles: str,
) -> None:
    """Score one molecule against the project's annotators, or one model."""
    single = source is not None or model_id is not None
    if single and (source is None or model_id is None):
        click.secho("--source and --model go together.", fg="red")
        sys.exit(1)

    from ...config import load_annotator, load_annotators, load_seeds
    from ...models.annotator import NEEDS_SEED, TanimotoAnnotator
    from ...optimize import annotate, name_seeds
    from ...project import PROJECT_FILE, locate_project

    apart = []  # Tanimoto annotators that cannot be scored: no seed
    try:
        if single:
            # the seeds (for tanimoto) are the project's: here, or --path
            marker = None if path is None else locate_project(path) / PROJECT_FILE
            config = None if marker is None else str(marker)
            model_id, _, version = model_id.partition("@")
            annotator = load_annotator(source, model_id, version or None)
            nearest = {}
            if isinstance(annotator, TanimotoAnnotator):
                annotator = annotator.against(name_seeds(load_seeds(config)))
                nearest = annotator.nearest([smiles])
            value = annotator.score([smiles]).get(smiles, float("nan"))
        else:
            marker = locate_project(path) / PROJECT_FILE
            annotators = load_annotators(str(marker))
            seeds = load_seeds(str(marker))
            if not seeds:
                apart = [
                    s for s in annotators if isinstance(s.annotator, TanimotoAnnotator)
                ]
                annotators = [s for s in annotators if s not in apart]
                if not annotators:
                    raise ValueError(NEEDS_SEED)
            result = annotate(smiles, annotators, list(seeds))
    except (ValueError, RuntimeError, FileNotFoundError) as e:
        click.secho(str(e), fg="red")
        sys.exit(1)

    click.echo(f"smiles: {smiles}")
    if single:
        click.echo(f"  {model_id}: {value}{_nearest(nearest.get(smiles))}")
        return
    row = result.iloc[0]
    for spec in annotators:
        click.echo(
            f"  {spec.annotator_id} [{spec.priority}] "
            f"({_describe(spec)}): {row[spec.annotator_id]}"
            + (
                _nearest(row["nearest_seed"])
                if isinstance(spec.annotator, TanimotoAnnotator)
                else ""
            )
        )
    for spec in apart:
        click.secho(
            f"  {spec.annotator_id} [{spec.priority}] ({_describe(spec)}): needs a "
            "seed (input/seeds.csv); not counted",
            fg="yellow",
        )
    primaries = [spec for spec in annotators if spec.priority == "primary"]
    guards = [spec for spec in annotators if spec.priority == "guard-rail"]
    if primaries and not has_cutoff(primaries[0]):
        click.secho("primary: no cutoff (optimized)", fg="cyan")
    elif primaries:
        met = bool(row["cutoff_satisfied"])
        click.secho(
            f"primary cutoff {'satisfied' if met else 'NOT satisfied'}",
            fg="green" if met else "yellow",
        )
    if guards:
        met = bool(row["guardrails_satisfied"])
        click.secho(
            f"guard-rails {'all satisfied' if met else 'NOT all satisfied'}",
            fg="green" if met else "yellow",
        )


def _nearest(seed) -> str:
    """The seed a Tanimoto value is about, after it."""
    return f" (nearest seed: {seed})" if isinstance(seed, str) else ""


def _describe(spec) -> str:
    """The cutoff as the user wrote it: '>= 0.5', '<= 3', '250-450', or 'optimized'."""
    if not has_cutoff(spec):
        return f"optimized, {spec.direction}"
    if spec.direction == "range":
        low, high = spec.cutoff
        return f"{low:g}-{high:g}"
    return f"{'>=' if spec.direction == 'higher' else '<='} {spec.cutoff:g}"
