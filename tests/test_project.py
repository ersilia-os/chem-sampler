import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from chemsampler.cli import cli
from chemsampler.config import load_inputs, load_seeds
from chemsampler.project import (
    PROJECT_FILE,
    TEMPLATES,
    Project,
    create_project,
    find_project,
)

from .conftest import write_profiles


def test_init_creates_only_what_a_project_owns(tmp_path):
    created = create_project(tmp_path / "run")

    root = tmp_path / "run"
    # no .gitignore: a project is not a git repository, what to version is the user's
    assert sorted(p.name for p in root.iterdir()) == [PROJECT_FILE, "input", "runs"]
    # relative, so a copied or moved project keeps working
    assert json.loads((root / PROJECT_FILE).read_text()) == {
        "path_to_input": "input",
        "path_to_runs": "runs",
    }
    assert sorted(p.name for p in (root / "input").iterdir()) == sorted(TEMPLATES)
    assert sorted(TEMPLATES) == ["annotators.csv", "input.csv", "samplers.csv"]
    assert PROJECT_FILE in created and "input/" in created and "runs/" in created


def test_a_project_holds_no_model_folder(tmp_path):
    # models run from images, kept per machine: a project names only its own folders
    create_project(tmp_path)

    marker = json.loads((tmp_path / PROJECT_FILE).read_text())

    assert sorted(marker) == ["path_to_input", "path_to_runs"]


def test_init_is_safe_to_repeat_and_keeps_edited_inputs(tmp_path):
    create_project(tmp_path)
    (tmp_path / "input" / "samplers.csv").write_text("model,version\neos8vud,v1\n")

    again = create_project(tmp_path)

    assert again == []
    assert (
        tmp_path / "input" / "samplers.csv"
    ).read_text() == "model,version\neos8vud,v1\n"


def test_init_fills_in_only_what_is_missing(tmp_path):
    create_project(tmp_path)
    (tmp_path / "runs").rmdir()
    (tmp_path / "input" / "samplers.csv").unlink()

    assert sorted(create_project(tmp_path)) == ["input/samplers.csv", "runs/"]


def test_a_custom_layout_in_the_marker_file_is_respected(tmp_path):
    (tmp_path / PROJECT_FILE).write_text(json.dumps({"path_to_input": "csvs"}))

    create_project(tmp_path)
    project = Project.load(tmp_path)

    assert project.input == tmp_path / "csvs"
    assert (tmp_path / "csvs" / "annotators.csv").is_file()
    assert project.runs == tmp_path / "runs"  # the default for a key it omits


def test_a_marker_of_chemsampler_0_1_is_explained(tmp_path):
    (tmp_path / PROJECT_FILE).write_text(
        json.dumps({"path_to_model_repositories": "models", "path_to_envs": "envs"})
    )

    with pytest.raises(ValueError, match=r"no longer uses.*Delete those keys"):
        Project.load(tmp_path)


def test_the_project_is_found_from_any_subfolder(tmp_path):
    create_project(tmp_path)
    deep = tmp_path / "runs" / "2026-10-29_16-51-01"
    deep.mkdir(parents=True)

    assert find_project(deep) == tmp_path.resolve()
    assert find_project(tmp_path / "input") == tmp_path.resolve()


def test_no_project_is_found_outside_one(tmp_path):
    assert find_project(tmp_path) is None


def test_a_broken_marker_file_is_explained(tmp_path):
    (tmp_path / PROJECT_FILE).write_text("[1, 2]")
    with pytest.raises(ValueError, match="expected a JSON object"):
        Project.load(tmp_path)

    (tmp_path / PROJECT_FILE).write_text("{oops")
    with pytest.raises(ValueError, match="not valid JSON"):
        Project.load(tmp_path)


def test_the_templates_are_valid_inputs_for_the_shipped_catalog(tmp_path):
    create_project(tmp_path)

    inputs = load_inputs(path_to_input=str(tmp_path / "input"))

    assert [s.model_id for s in inputs.samplers] == ["eos3pu0", "eos633t"]
    assert inputs.seeds == ("CC(C)CC1=CC=C(C=C1)C(C)C(=O)O",)
    assert [a.annotator_id for a in inputs.annotators] == ["eos4zfy", "mw", "qed"]
    assert load_seeds(path_to_input=str(tmp_path / "input")) == (
        "CC(C)CC1=CC=C(C=C1)C(C)C(=O)O",
    )


# --- the init command ---------------------------------------------------------------


@pytest.fixture
def here(tmp_path, monkeypatch):
    """An empty working directory, apart from the store the suite points at."""
    work = tmp_path / "work"
    work.mkdir()
    monkeypatch.chdir(work)
    return work


def init(*args):
    return CliRunner().invoke(cli, ["init", *args])


def snapshot(folder):
    return {
        p.relative_to(folder): p.read_bytes() if p.is_file() else None
        for p in folder.rglob("*")
    }


def test_init_without_a_path_makes_a_dummy_project_and_nothing_else(here, store_root):
    result = init()

    assert result.exit_code == 0, result.output
    assert [p.name for p in here.iterdir()] == ["chemsampler-test"]
    assert (here / "chemsampler-test" / PROJECT_FILE).is_file()
    assert "Project ready" in result.output and "input/" in result.output
    assert "dummy project" in result.output
    assert "Next: cd chemsampler-test," in result.output
    assert not store_root.exists()  # only fetch makes the store


@pytest.mark.parametrize("flag", ["-p", "--path"])
def test_init_makes_the_folder_it_is_given(here, flag):
    result = init(flag, "a/b/run")

    assert result.exit_code == 0, result.output
    assert (here / "a" / "b" / "run" / PROJECT_FILE).is_file()
    assert "dummy" not in result.output
    assert "Next: cd a/b/run," in result.output


@pytest.mark.parametrize(
    "args, name",
    [([], "chemsampler-test"), (["-p", "mine"], "mine"), (["--path", "."], ".")],
)
def test_init_never_writes_into_a_project_that_exists(here, args, name):
    create_project(here / name)
    (here / name / "input" / "annotators.csv").write_text("edited\n")
    (here / name / "input" / "samplers.csv").unlink()
    before = snapshot(here)

    result = init(*args)

    assert result.exit_code == 1
    assert "already exists" in result.stderr
    assert snapshot(here) == before  # not even the missing template comes back


@pytest.mark.parametrize(
    "make",
    [Path.mkdir, Path.touch, lambda path: path.symlink_to(path.parent / "nowhere")],
    ids=["empty folder", "file", "dangling link"],
)
def test_any_path_that_exists_counts_as_taken(here, make):
    make(here / "chemsampler-test")
    before = snapshot(here)

    default = init()
    explicit = init("-p", "chemsampler-test")

    for result in (default, explicit):
        assert result.exit_code == 1
        assert "already exists" in result.stderr
    assert snapshot(here) == before
    assert not (here / "nowhere").exists()  # a link is never followed


def test_init_takes_the_name_without_a_flag(here):
    result = init("run")

    assert result.exit_code == 0, result.output
    assert (here / "run" / PROJECT_FILE).is_file()
    assert "dummy" not in result.output


def test_init_refuses_two_names(here):
    result = init("run", "-p", "other")

    assert result.exit_code == 2 and "not both" in result.stderr
    assert list(here.iterdir()) == []


def test_init_from_copies_the_inputs_of_another_project(here):
    create_project(here / "first")
    source = here / "first" / "input"
    (source / "input.csv").write_text("smiles\nCCO\n")
    (source / "samplers.csv").unlink()
    (here / "first" / "runs" / "old").mkdir()
    before = snapshot(here / "first")

    result = init("second", "--from", "first/input")  # a folder in it does too

    assert result.exit_code == 0, result.output
    copy = here / "second"
    assert (copy / "input" / "input.csv").read_text() == "smiles\nCCO\n"
    # what it lacks comes from the examples
    assert (copy / "input" / "samplers.csv").read_text() == TEMPLATES["samplers.csv"]
    assert list((copy / "runs").iterdir()) == []  # its inputs, not its results
    assert snapshot(here / "first") == before


def test_init_from_something_else_creates_nothing(here):
    (here / "plain").mkdir()

    for source in ("plain", "nowhere"):
        result = init("run", "--from", source)
        assert result.exit_code == 1 and "not in a project" in result.stderr
    assert [p.name for p in here.iterdir()] == ["plain"]


def test_a_failed_init_leaves_nothing_that_blocks_a_retry(here, monkeypatch):
    from chemsampler import project

    real = project.create_project
    calls = []

    def fails_once(root, *folders):
        calls.append(root)
        if len(calls) == 1:
            (Path(root) / PROJECT_FILE).write_text("{}")
            raise OSError("disk full")
        return real(root, *folders)

    monkeypatch.setattr(project, "create_project", fails_once)
    (here / "kept").mkdir()

    failed = init("-p", "kept/run")
    retried = init("-p", "kept/run")

    assert failed.exit_code == 1 and "disk full" in failed.stderr
    assert retried.exit_code == 0, retried.output
    assert len(calls) == 2  # the retry was not refused as "already exists"
    assert (here / "kept" / "run" / "input").is_dir()


def test_a_failed_init_removes_the_half_made_folder(here, monkeypatch):
    from chemsampler import project

    def half_done(root, *folders):
        (Path(root) / PROJECT_FILE).write_text("{}")
        raise OSError("disk full")

    monkeypatch.setattr(project, "create_project", half_done)
    (here / "kept").mkdir()

    result = init("-p", "kept/run")

    assert result.exit_code == 1
    assert [p.name for p in here.iterdir()] == ["kept"]
    assert list((here / "kept").iterdir()) == []  # a parent that was there stays


def test_the_next_step_names_the_folder_to_cd_into(here, tmp_path):
    outside = init("-p", str(tmp_path / "elsewhere"))
    spaced = init("-p", "my run")

    assert f"Next: cd {tmp_path / 'elsewhere'}," in outside.output
    assert "Next: cd 'my run'," in spaced.output


def test_init_records_the_project_s_folders(here, store_root):
    result = init("-p", "run")

    assert result.exit_code == 0, result.output
    assert json.loads((here / "run" / PROJECT_FILE).read_text()) == {
        "path_to_input": "input",
        "path_to_runs": "runs",
    }
    assert not store_root.exists()  # fetch makes it


def test_init_no_longer_takes_model_folders(here):
    result = init("-p", "run", "--models", "mine")

    assert result.exit_code == 2 and "No such option" in result.output
    assert not (here / "run").exists()


def test_a_copied_project_uses_its_own_folders(here, store_root):
    import shutil

    init("-p", "run")
    shutil.copytree(here / "run", here / "copy")
    (here / "copy" / "input" / "input.csv").write_text("smiles\nCCO\n")

    assert load_seeds(config=str(here / "copy" / PROJECT_FILE)) == ("CCO",)


def test_init_says_to_set_up_a_cluster_when_there_is_none(here, store_root):
    result = init("-p", "run")

    assert "Before fetch: no cluster profile" in result.output
    assert "chemsampler config --example" in result.output


def test_init_says_nothing_more_with_a_cluster_profile(here, store_root):
    write_profiles(store_root, {"lab": {}})

    result = init("-p", "run")

    assert result.exit_code == 0, result.output
    assert "Before fetch" not in result.output
