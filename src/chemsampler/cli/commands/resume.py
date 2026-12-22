import sys

import click

from ..create_cli import chemsampler_cli
from ..options import project_option

#: Options of older runs that a run can no longer take, so cannot resume with.
_REMOVED_OPTIONS = ("tanimoto_cutoff", "original_seed_smiles")


@chemsampler_cli.command(
    "resume", short_help="Continue a stopped run from the rounds it finished."
)
@project_option
@click.argument("run", required=False)
def resume_cmd(path: str | None, run: str | None) -> None:
    """
    Continue a stopped run from the rounds it finished: RUN is its folder or its
    id (`a3f9c2`); the latest run by default.
    """
    from ... import runs
    from ...config import load_inputs
    from ...project import PROJECT_FILE, Project, locate_project
    from ...utils.logging import logger
    from .run import SETTINGS, execute

    try:
        root = locate_project(path)
        run_dir = runs.find_run(Project.load(root).runs, run)
        record = runs.read_record(run_dir)
        if not (run_dir / runs.INPUT_FOLDER).is_dir() or "status" not in record.get(
            "run", {}
        ):
            raise ValueError(
                f"{run_dir} was made before chemsampler could resume runs: it has "
                "no copy of its inputs"
            )
        if any(record["run"].get(k) is not None for k in _REMOVED_OPTIONS):
            raise ValueError(
                f"{run_dir.name} was made by an older chemsampler with "
                "--tanimoto-cutoff or --original-seed-smiles, which runs no longer "
                "take (a Tanimoto limit is now an annotator, rdkit,tanimoto): start "
                "it again"
            )
        if record["run"]["status"] == "finished":
            click.secho(f"{run_dir.name} already finished: see {run_dir}", fg="green")
            return
        if "mode" in record["run"]:
            raise ValueError(
                f"{run_dir.name} was made by an older chemsampler, before runs had "
                "one primary annotator and new output columns: start it again"
            )
        seeds_by_id = isinstance(record["run"].get("seeds"), dict)
        if not seeds_by_id:
            raise ValueError(
                f"{run_dir.name} was made by an older chemsampler, before all "
                "seeds shared each round: start it again"
            )
        if "path_to_envs" in record:
            raise ValueError(
                f"{run_dir.name} was made by an older chemsampler, whose models ran "
                "from clones and conda environments: start it again"
            )
        if any(name not in record["run"] for name in SETTINGS):
            raise ValueError(
                f"{run_dir.name} was made by an older chemsampler, before runs "
                "rated seed-sampler pairs: start it again"
            )
        if "max_seed_tanimoto" in record["run"]:
            raise ValueError(
                f"{run_dir.name} was made by an older chemsampler, before tanimoto "
                "compared compounds with all the seeds so far: start it again"
            )
        if "samplers" not in record:
            raise ValueError(
                f"{run_dir.name} was made by an older chemsampler, before "
                "generators and similarity models were one list of samplers: start "
                "it again"
            )
        logger.set_quiet_mode(not record["run"]["verbose"])
        record["run"].setdefault("project", root.name)  # runs before run ids
        # the inputs as the run found them, not as the project has them now
        inputs = load_inputs(
            str(root / PROJECT_FILE),
            path_to_input=str(run_dir / runs.INPUT_FOLDER),
        )
    except (ValueError, RuntimeError, FileNotFoundError) as e:
        click.secho(str(e), fg="red")
        sys.exit(1)

    click.echo(f"Resuming {run_dir.name} ({record['run']['status']}).")
    execute(inputs, record, run_dir)
