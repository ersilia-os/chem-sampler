import json

import pytest
from click.testing import CliRunner

from chemsampler.cli import cli


def _store(**env):
    return CliRunner().invoke(cli, ["store"], env=env)


def test_the_folder_shows_its_images_and_profiles(store_root, fake_images):
    fake_images("eos4zfy", "eos9p57")
    profiles = {
        "default": "lab",
        "lab": {"ssh": "login", "sif": "/c/sif", "work": "/c/work"},
        "cloud": {},
    }
    (store_root / "hpc.json").write_text(json.dumps(profiles))

    result = _store()

    assert result.exit_code == 0, result.output
    assert f"chemsampler's folder: {store_root}   (set by $CHEMSAMPLER_HOME)" in (
        result.output
    )
    assert "sif/       2 image(s), 0.0 GB: eos4zfy v1, eos9p57 v1" in result.output
    assert "hpc.json   2 profile(s):" in result.output
    assert "lab (default): ssh login, sif /c/sif, work /c/work" in result.output
    assert "cloud: ssh -, sif -, work -" in result.output


def test_a_new_folder_says_how_it_is_made(store_root):
    result = _store()

    assert result.exit_code == 0
    assert "not created yet" in result.output
    assert "export CHEMSAMPLER_HOME=/path/to/.chemsampler" in result.output


def test_no_profiles_says_what_to_do(store_root):
    store_root.mkdir(parents=True, exist_ok=True)

    result = _store()

    assert "hpc.json   none: write one (docs/hpc.md) or pass --local" in result.output


def test_without_the_variable_the_default_is_shown_and_not_made(tmp_path):
    result = _store(CHEMSAMPLER_HOME="", HOME=str(tmp_path))

    assert result.exit_code == 0, result.output
    expected = f"chemsampler's folder: {tmp_path / '.chemsampler'}   (the default"
    assert expected in result.output
    assert "not created yet" in result.output
    assert not (tmp_path / ".chemsampler").exists()


def test_a_malformed_profiles_file_is_reported(store_root):
    store_root.mkdir(parents=True, exist_ok=True)
    (store_root / "hpc.json").write_text("[1]")

    result = _store()

    assert result.exit_code == 0, result.output
    assert "hpc.json   malformed:" in result.output


@pytest.mark.parametrize("name", sorted(cli.commands))
def test_each_command_is_described_in_one_paragraph(name):
    # details belong in the README and docs/, not in --help
    assert "\n\n" not in (cli.commands[name].help or "").strip()
