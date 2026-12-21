import pytest

from chemsampler.hub import sif
from chemsampler.hub.client import HubModel

from .conftest import make_image


def test_a_model_runs_from_its_image_with_a_clean_environment(
    tmp_path, store_root, fake_images, monkeypatch
):
    # what reaches the model: a variable of ours must not
    run_sh = "#!/bin/bash\necho smiles,leak,nousersite > $3\n"
    run_sh += 'echo "C,${LEAK:-none},$PYTHONNOUSERSITE" >> $3\n'
    fake_images("eos9taz", run_sh=run_sh)
    monkeypatch.setenv("LEAK", "yes")

    table = HubModel("eos9taz", "v1").run(["C"])

    assert table.to_dict("records") == [
        {"smiles": "C", "leak": "none", "nousersite": 1}
    ]


def test_the_command_line_is_singularity_exec_with_the_folder_bound(tmp_path):
    argv = sif.run_argv("/s/eos9taz_v1.sif", "/opt/fw", "/tmp/job", "out.csv")

    assert argv[:4] == ["singularity", "exec", "--cleanenv", "--bind"]
    assert argv[4] == "/tmp/job"
    assert argv[5:7] == ["--env", "PYTHONNOUSERSITE=1"]
    assert argv[7:] == [
        "/s/eos9taz_v1.sif",
        "bash",
        "/opt/fw/run.sh",
        "/opt/fw",
        "/tmp/job/input.csv",
        "/tmp/job/out.csv",
    ]


def test_a_model_without_its_image_says_which_fetch_to_run(store_root):
    with pytest.raises(
        ValueError,
        match=r"no image in .*sif for eos9taz v1: run `chemsampler fetch --local "
        r"eos9taz@v1`",
    ):
        HubModel("eos9taz", "v1").run(["C"])


def test_an_image_without_its_record_is_not_fetched(store_root):
    make_image(store_root / "sif", "eos9taz")
    (store_root / "sif" / "eos9taz_v1.sif.json").unlink()  # an interrupted fetch

    with pytest.raises(ValueError, match="no image in"):
        HubModel("eos9taz", "v1").run(["C"])


def test_a_failing_model_says_what_it_printed(fake_images):
    fake_images("eos9taz", run_sh="#!/bin/bash\necho broken >&2\nexit 3\n")

    with pytest.raises(
        RuntimeError, match=r"(?s)eos9taz: run.sh failed \(exit 3\).*broken"
    ):
        HubModel("eos9taz", "v1").run(["C"])


def test_without_singularity_the_error_says_so(fake_images, monkeypatch):
    fake_images("eos9taz")
    monkeypatch.setenv("PATH", "/nonexistent")

    with pytest.raises(RuntimeError, match="singularity is not installed here"):
        HubModel("eos9taz", "v1").run(["C"])
