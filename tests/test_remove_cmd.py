import json

import pytest
from click.testing import CliRunner

from chemsampler import config
from chemsampler.cli import cli, options

from .conftest import make_image, make_project


@pytest.fixture(autouse=True)
def _no_hub_check(monkeypatch):
    monkeypatch.setattr(config, "validate_models", lambda **kwargs: None)


@pytest.fixture
def project(tmp_path, monkeypatch):
    """A project whose inputs use eos9taz, eos8nyg and eos4zfy (all v1)."""
    make_project(tmp_path / "proj")
    monkeypatch.chdir(tmp_path / "proj")
    return tmp_path / "proj"


def _remove(*args, ask=False, answer=None, monkeypatch=None):
    if monkeypatch is not None:
        monkeypatch.setattr(options, "can_ask", lambda: ask)
    return CliRunner().invoke(cli, ["remove", *args], input=answer)


def _left(folder) -> list[str]:
    return sorted(p.name for p in folder.glob("*.sif*"))


def test_named_images_are_removed_with_their_records(project, store_root, fake_images):
    fake_images("eos9p57", "eos9taz")

    result = _remove("--local", "-f", "eos9p57")

    assert result.exit_code == 0, result.output
    assert "Removed 1 image(s): eos9p57_v1.sif" in result.output
    assert _left(store_root / "sif") == ["eos9taz_v1.sif", "eos9taz_v1.sif.json"]


def test_a_version_picks_one_image_and_none_means_all(project, store_root, fake_images):
    fake_images("eos9p57")
    fake_images("eos9p57", version="v2")

    one = _remove("--local", "-f", "eos9p57@v2")
    assert one.exit_code == 0 and _left(store_root / "sif") == [
        "eos9p57_v1.sif",
        "eos9p57_v1.sif.json",
    ]
    fake_images("eos9p57", version="v2")
    both = _remove("--local", "-f", "eos9p57")
    assert both.exit_code == 0 and _left(store_root / "sif") == []


def test_removing_what_the_project_uses_says_so(project, fake_images):
    fake_images("eos9taz")

    result = _remove("--local", "-f", "eos9taz")

    assert "eos9taz v1 is used by this project" in result.output
    assert "may use this folder" in result.output


def test_unused_keeps_what_the_inputs_name_at_their_version(
    project, store_root, fake_images
):
    fake_images("eos9taz", "eos8nyg", "eos9p57")
    fake_images("eos8nyg", version="v2")

    result = _remove("--local", "-f", "--unused")

    assert result.exit_code == 0, result.output
    assert _left(store_root / "sif") == [
        "eos8nyg_v1.sif",
        "eos8nyg_v1.sif.json",
        "eos9taz_v1.sif",
        "eos9taz_v1.sif.json",
    ]


def test_nothing_is_removed_without_an_answer(
    project, store_root, fake_images, monkeypatch
):
    fake_images("eos9p57")

    refused = _remove("--local", "eos9p57", monkeypatch=monkeypatch)
    declined = _remove(
        "--local", "eos9p57", ask=True, answer="n\n", monkeypatch=monkeypatch
    )

    assert refused.exit_code == 1 and "with -f" in refused.output
    assert declined.exit_code == 0 and "Nothing removed." in declined.output
    assert _left(store_root / "sif") == ["eos9p57_v1.sif", "eos9p57_v1.sif.json"]


def test_an_image_that_is_not_there_is_said(project, fake_images):
    result = _remove("--local", "-f", "eos1abc")

    assert result.exit_code == 1
    assert "eos1abc: no image on this machine" in result.output


def test_rdkit_scores_have_nothing_to_remove(project):
    result = _remove("--local", "-f", "qed")

    assert result.exit_code == 1 and "computed by chemsampler itself" in result.output


def test_ids_or_unused_one_of_the_two(project):
    assert _remove("--local").exit_code == 2
    assert _remove("--local", "--unused", "eos9taz").exit_code == 2


def test_a_cluster_s_image_is_removed_there(project, tmp_path, store_root):
    # no `ssh`: the same commands run here, on a folder standing in for the cluster's
    there = tmp_path / "cluster-sif"
    make_image(there, "eos9p57")
    store_root.mkdir(parents=True, exist_ok=True)
    (store_root / "hpc.json").write_text(json.dumps({"lab": {"sif": str(there)}}))

    result = _remove("-f", "eos9p57")

    assert result.exit_code == 0, result.output
    assert f"Removing from the cluster of profile 'lab' ({there})" in result.output
    assert _left(there) == []
