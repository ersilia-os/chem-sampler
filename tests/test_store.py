import json

import pytest

from chemsampler import store

from .conftest import write_profiles


@pytest.mark.parametrize("unset", ["delete", "empty"])
def test_the_folder_defaults_to_dot_chemsampler_in_home(tmp_path, monkeypatch, unset):
    monkeypatch.setenv("HOME", str(tmp_path / "me"))
    if unset == "delete":
        monkeypatch.delenv(store.HOME_VARIABLE)
    else:
        monkeypatch.setenv(store.HOME_VARIABLE, "")

    assert store.home() == tmp_path / "me" / ".chemsampler"


def test_a_home_shortcut_in_the_variable_is_expanded(tmp_path, monkeypatch):
    monkeypatch.setenv("HOME", str(tmp_path / "me"))
    monkeypatch.setenv(store.HOME_VARIABLE, "~/shared/.chemsampler")

    assert store.home() == tmp_path / "me" / "shared" / ".chemsampler"


def test_local_images_go_where_config_json_says(store_root, tmp_path):
    assert store.local_sif() == store_root / "sif"  # no config.json

    write_profiles(store_root, {}, sif=str(tmp_path / "big-disk" / "sif"))

    assert store.local_sif() == tmp_path / "big-disk" / "sif"


@pytest.mark.parametrize(
    "data, message",
    [
        ({"sif": "sif"}, "'sif' must be an absolute path on this machine"),
        ({"irb": {}}, r"unknown key\(s\) \['irb'\].*under \"clusters\""),
        ({"clusters": []}, "'clusters' must map profile names"),
    ],
)
def test_a_malformed_config_json_is_explained(store_root, data, message):
    store_root.mkdir()
    (store_root / "config.json").write_text(json.dumps(data))

    with pytest.raises(ValueError, match=message):
        store.read_config()


def test_an_old_hpc_json_is_refused_with_how_to_convert_it(store_root):
    store_root.mkdir()
    (store_root / "hpc.json").write_text("{}")

    with pytest.raises(ValueError, match='rename it config.json.*"clusters"'):
        store.read_config()
