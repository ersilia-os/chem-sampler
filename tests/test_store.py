import pytest

from chemsampler import store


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
