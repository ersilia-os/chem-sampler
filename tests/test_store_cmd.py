import json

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
