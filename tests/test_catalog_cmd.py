import re

import pytest
from click.testing import CliRunner

from chemsampler import config
from chemsampler.cli import cli
from chemsampler.hub import catalog
from chemsampler.hub.catalog import CatalogEntry, write_catalog

from .conftest import make_image, make_project, write_profiles

ENTRIES = [
    CatalogEntry(*entry)
    for entry in (
        ("samplers", "eos9p57", "CReM Growth", "Sampling", "Generation", "v1", 10**9),
        ("samplers", "eos9taz", "MoLeR", "Sampling", "Generation", "v1", 10**9),
        ("samplers", "eos8nyg", "Reference library", "Sampling")
        + ("Similarity search", "v1", 10**9),
        # chemsampler does not support this one, and the last has no image
        ("samplers", "eos2a9n", "ChEMBL search", "Sampling")
        + ("Similarity search", "v1", 10**9),
        ("annotators", "eos4zfy", "MAIP malaria", "Annotation", "", "v3", 12 * 10**7),
        ("annotators", "eos1aaa", "No image malaria", "Annotation", "", "", 0),
    )
]

HEADER = ["role", "model", "version", "used", "release", "size", "fetched", "title"]


@pytest.fixture(autouse=True)
def hub_catalog(tmp_path, monkeypatch):
    """A small catalog file, and no Hub check of the project's models."""
    path = tmp_path / "hub-catalog.csv"
    write_catalog(ENTRIES, path)
    monkeypatch.setattr(catalog, "CATALOG_PATH", path)
    monkeypatch.setattr(config, "validate_models", lambda **kwargs: None)
    return path


@pytest.fixture
def project(tmp_path, monkeypatch):
    """A project whose inputs use eos9taz, eos8nyg and eos4zfy, all v1."""
    make_project(tmp_path / "proj")
    monkeypatch.chdir(tmp_path / "proj")
    return tmp_path / "proj"


def _catalog(*args):
    return CliRunner().invoke(cli, ["catalog", *args])


def _cells(output, model):
    """The table row of `model` as {column: cell}; cells are separated by 2+ spaces."""
    for line in output.splitlines():
        parts = re.split(r"\s{2,}", line.strip())
        if len(parts) > 1 and parts[1] == model and parts[0] != "role":
            return dict(zip(HEADER, parts))
    raise AssertionError(f"no row for {model} in:\n{output}")


# --- what has been fetched ---------------------------------------------------------------


def test_the_local_listing_says_where_it_looked_and_what_it_found(
    store_root, fake_images
):
    fake_images("eos9p57", "eos8nyg", "eos4zfy")

    result = _catalog("--local")

    assert result.exit_code == 0, result.output
    assert f"Images on this machine ({store_root / 'sif'})" in result.output
    assert _cells(result.output, "eos9p57") == {
        "role": "samplers",
        "model": "eos9p57",
        "version": "v1",
        "used": "no",
        "release": "v1.0.0",
        "size": "0.00 GB",
        "fetched": "2026-12-21",
        "title": "CReM Growth",
    }
    assert "3 image(s)" in result.output


def test_a_project_marks_what_it_uses_and_names_what_is_missing(project, fake_images):
    fake_images("eos9taz", "eos9p57")
    fake_images("eos8nyg", version="v2")  # the project asks for v1

    result = _catalog("--local")

    assert result.exit_code == 0, result.output
    assert _cells(result.output, "eos9taz")["used"] == "yes"
    assert _cells(result.output, "eos9p57")["used"] == "no"
    assert _cells(result.output, "eos8nyg")["used"] == "no"
    assert "not fetched there: eos8nyg v1, eos4zfy v1" in result.output
    assert "Run `chemsampler fetch --local`" in result.output


def test_the_role_filter_applies_to_the_listing(store_root, fake_images):
    fake_images("eos9taz", "eos8nyg", "eos4zfy")

    result = _catalog("--local", "--role", "samplers")

    assert "eos8nyg" in result.output and "eos9taz" in result.output
    assert "eos4zfy" not in result.output


def test_an_empty_folder_says_how_to_fill_it(store_root):
    result = _catalog("--local")

    assert result.exit_code == 0
    assert "No images here yet" in result.output


def test_half_fetched_images_are_not_listed(store_root, fake_images):
    fake_images("eos9taz")
    (store_root / "sif" / "eos9taz_v1.sif.json").unlink()  # the image, no record

    result = _catalog("--local")

    assert "No images here yet" in result.output


def test_a_cluster_s_images_are_read_from_its_profile(tmp_path, store_root):
    # no `ssh`: the same commands run here, on a folder standing in for the cluster's
    there = tmp_path / "cluster-sif"
    make_image(there, "eos4zfy")
    store_root.mkdir(parents=True, exist_ok=True)
    write_profiles(store_root, {"lab": {"sif": str(there)}})

    result = _catalog()

    assert result.exit_code == 0, result.output
    assert f"Images on the cluster of profile 'lab' ({there})" in result.output
    assert _cells(result.output, "eos4zfy")["role"] == "annotators"


def test_a_profile_without_sif_is_explained(store_root):
    store_root.mkdir(parents=True, exist_ok=True)
    write_profiles(store_root, {"lab": {}})

    result = _catalog()

    assert result.exit_code == 1 and "profile 'lab' has no 'sif'" in result.output


def test_a_listing_prints_only_the_listing(project, monkeypatch, caplog, fake_images):
    # the real model check, which is what logs "Checking models against the catalog"
    monkeypatch.setattr(config, "validate_models", catalog.validate_models)
    fake_images("eos9taz", "eos8nyg", "eos4zfy")

    with caplog.at_level("INFO"):
        result = _catalog("--local")

    assert result.exit_code == 0, result.output
    assert any("eos9taz" in line for line in result.output.splitlines())  # it did look
    assert not [r for r in caplog.records if r.levelname == "INFO"]
    assert "Checking models against the catalog" not in result.output


# --- what the Hub offers ---------------------------------------------------------------


def test_the_hub_view_counts_each_kind_and_what_is_fetched(store_root, fake_images):
    fake_images("eos9taz", "eos8nyg")

    result = _catalog("--hub", "--local")

    assert result.exit_code == 0, result.output
    assert "catalog built" in result.output and "ersilia 0.1.62" in result.output
    assert any(
        line.split()[:3] == ["samplers", "3", "models,"] and "2 fetched" in line
        for line in result.output.splitlines()
    )
    assert "Left out: 1 that chemsampler cannot run, 1 with no image" in result.output
    assert "--role" in result.output and "--hub malaria" in result.output


def test_the_hub_view_lists_one_kind_and_marks_it(store_root, fake_images):
    fake_images("eos8nyg")

    result = _catalog("--hub", "--local", "--role", "samplers")

    rows = [re.split(r"\s{2,}", x.strip()) for x in result.output.splitlines()]
    assert ["samplers", "eos9taz@v1", "1.00 GB", "no", "MoLeR", "[generation]"] in rows
    assert ["samplers", "eos8nyg@v1", "1.00 GB", "yes", "Reference library"] + [
        "[similarity search]"
    ] in rows
    assert "eos2a9n" not in result.output and "3 model(s)." in result.output


def test_the_hub_view_can_be_searched(store_root, fake_images):
    fake_images("eos4zfy")  # v1: not the version the Hub has now

    found = _catalog("--hub", "--local", "MALARIA")
    both = _catalog("--hub", "--local", "crem", "growth")
    none = _catalog("--hub", "--local", "crem", "malaria")

    row = ["annotators", "eos4zfy@v3", "0.12 GB", "no", "MAIP malaria"]
    assert row in [re.split(r"\s{2,}", x.strip()) for x in found.output.splitlines()]
    assert "1 model(s)." in found.output and "1 with no image" in found.output
    assert "eos9p57@v1" in both.output and "1 model(s)." in both.output
    assert none.exit_code == 0 and "0 model(s)." in none.output


def test_the_fetched_images_can_be_searched(store_root, fake_images):
    fake_images("eos9taz", "eos4zfy")

    found, none = _catalog("--local", "malaria"), _catalog("--local", "tuberculosis")

    assert "eos4zfy" in found.output and "eos9taz" not in found.output
    assert "None of the 2 image(s) here matches" in none.output
    assert "`chemsampler catalog --hub tuberculosis`" in none.output


def test_the_hub_view_needs_no_profile(store_root):
    result = _catalog("--hub")  # no config.json: nothing is marked, nothing fails

    assert result.exit_code == 0, result.output
    assert "0 fetched" in result.output


def test_the_hub_view_needs_a_readable_catalog(hub_catalog):
    hub_catalog.write_text("garbage")

    result = _catalog("--hub", "--local")

    assert result.exit_code == 1


# --- refreshing the catalog ------------------------------------------------------------


@pytest.mark.parametrize("flags", [["--hub"], ["--role", "samplers"], ["hiv"]])
def test_update_does_not_combine_with_listing_options(flags):
    result = _catalog("--update", *flags)

    assert result.exit_code == 2
    assert "cannot be combined" in result.output


def test_update_never_reads_the_images(store_root, monkeypatch):
    from chemsampler.cli import options

    def fail(*args, **kwargs):
        raise AssertionError("refreshing the catalog must not look at the images")

    monkeypatch.setattr(options, "image_folder", fail)
    monkeypatch.setattr(
        catalog,
        "update_catalog",
        lambda: catalog.CatalogUpdate(
            catalog.read_catalog(),
            catalog.read_catalog(),
            catalog.CatalogDiff((), ()),
            False,
        ),
    )

    result = _catalog("--update")

    assert result.exit_code == 0, result.output
    assert "Catalog is up to date" in result.output
