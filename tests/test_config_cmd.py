import json
import os
import shutil
from pathlib import Path

import pytest
from click.testing import CliRunner

from chemsampler.cli import cli

from .conftest import make_image, write_profiles

_SLURM = ("sbatch", "squeue", "sacct", "scancel", "sinfo", "singularity")


def _config(*args, **env):
    return CliRunner().invoke(cli, ["config", *args], env=env)


def test_it_shows_the_folder_the_profiles_and_the_local_images(store_root, tmp_path):
    local = tmp_path / "disk" / "sif"
    make_image(local, "eos9p57")
    write_profiles(
        store_root,
        {
            "default": "lab",
            "lab": {"ssh": "login", "account": "me", "nodes": ["n1", "n2"]},
            "cloud": {
                "sif": "/data/sif",
                "work": "/data/work",
                "models": {"eos8nyg": {"mem": "16G", "cpus": 8}},
            },
        },
        sif=str(local),
    )

    result = _config()

    assert result.exit_code == 0, result.output
    folder = f"chemsampler's folder: {store_root}   (set by $CHEMSAMPLER_HOME)"
    assert folder in result.output
    assert "config.json   2 cluster profile(s):" in result.output
    assert "    lab (default)" in result.output
    assert "ssh login, account me, partition -, qos -" in result.output
    assert "nodes n1, n2; each job: 1 CPU(s)" in result.output
    assert "      eos8nyg: mem 16G, cpus 8" in result.output
    assert "      sif  /data/sif" in result.output
    assert "To use another folder" not in result.output  # only without settings
    assert f"local images: 1, 0.0 GB in {local}: eos9p57 v1" in result.output


def test_without_a_file_it_says_how_to_write_one(store_root):
    result = _config()

    assert result.exit_code == 0, result.output
    assert "config.json   none: write one (`chemsampler config --new`" in (
        result.output
    )
    assert "export CHEMSAMPLER_HOME=/path/to/.chemsampler" in result.output
    assert ">> ~/.bashrc" in result.output


def test_without_the_variable_the_default_is_shown_and_not_made(tmp_path):
    result = _config(CHEMSAMPLER_HOME="", HOME=str(tmp_path))

    assert result.exit_code == 0, result.output
    expected = f"chemsampler's folder: {tmp_path / '.chemsampler'}   (the default"
    assert expected in result.output
    assert "not created yet" in result.output
    assert not (tmp_path / ".chemsampler").exists()


@pytest.mark.parametrize("text", ["[1]", '{"lab": {}}'])
def test_a_malformed_file_is_reported(store_root, text):
    store_root.mkdir()
    (store_root / "config.json").write_text(text)

    result = _config()

    assert result.exit_code == 0, result.output
    assert "config.json   malformed:" in result.output


def test_an_old_hpc_json_says_how_to_convert_it(store_root):
    store_root.mkdir()
    (store_root / "hpc.json").write_text("{}")

    result = _config()

    assert "is no longer read: rename it config.json" in result.output


def test_the_example_is_a_valid_config(store_root):
    result = _config("--example")

    assert result.exit_code == 0, result.output
    assert json.loads(result.output)["default"] == "mycluster"
    store_root.mkdir()
    (store_root / "config.json").write_text(result.output)
    shown = _config()
    assert "    mycluster (default)" in shown.output
    assert "malformed" not in shown.output


def test_new_writes_the_example_and_never_over_a_file(store_root):
    first = _config("--new")

    assert first.exit_code == 0, first.output
    path = store_root / "config.json"  # the folder did not exist
    assert f"written to {path}" in first.output
    assert path.read_text() == _config("--example").output
    assert "    mycluster (default)" in _config().output

    path.write_text('{"clusters": {}}')
    again = _config("--new")

    assert again.exit_code == 1 and "already exists" in again.stderr
    assert path.read_text() == '{"clusters": {}}'


def test_new_leaves_an_old_hpc_json_to_be_renamed(store_root):
    store_root.mkdir()
    (store_root / "hpc.json").write_text("{}")

    result = _config("--new")

    assert result.exit_code == 1 and "rename it config.json" in result.stderr
    assert [p.name for p in store_root.iterdir()] == ["hpc.json"]


@pytest.mark.parametrize(
    "args", [("--check",), ("--example",), ("--local",), ("--hpc", "lab")]
)
def test_new_goes_alone(store_root, args):
    result = _config("--new", *args)

    assert result.exit_code == 1
    assert not store_root.exists()


def _fake_cluster(tmp_path, missing=()):
    """A folder for PATH with fake Slurm commands (but `missing`), bash and mkdir."""
    bin_ = tmp_path / "bin"
    bin_.mkdir()
    for name in set(_SLURM) - set(missing):
        (bin_ / name).write_text("#!/bin/bash\necho node-a\n")
        (bin_ / name).chmod(0o755)
    for name in ("bash", "mkdir", "ls", "cat", "find", "sed", "test"):
        found = shutil.which(name)
        if found:
            (bin_ / name).symlink_to(found)
    return str(bin_)


def test_check_says_a_ready_profile_is_ready(store_root, tmp_path, monkeypatch):
    sif = tmp_path / "cluster" / "sif"
    make_image(sif, "eos9p57")
    work = tmp_path / "cluster" / "work"
    write_profiles(
        store_root, {"lab": {"sif": str(sif), "work": str(work), "nodes": ["node-a"]}}
    )
    monkeypatch.setenv("PATH", f"{_fake_cluster(tmp_path)}:{os.environ['PATH']}")

    result = _config("--check")

    assert result.exit_code == 0, result.output
    assert "Checking profile 'lab' on this machine" in result.output
    assert "1 image(s) in" in result.output
    assert "Profile 'lab' is ready." in result.output
    assert "No run folders left" in result.output
    assert work.is_dir()  # made, as a run would


def test_check_lists_the_folders_runs_left_in_work(store_root, tmp_path, monkeypatch):
    sif, work = tmp_path / "cluster" / "sif", tmp_path / "cluster" / "work"
    make_image(sif, "eos9p57")
    for left in ("proj/2026-12-21_14-20-03_7c01de", ".fetch/2026-12-21_15-00-00"):
        (work / left).mkdir(parents=True)
        (work / left / "job.sh").write_text("x" * 4096)
    (work / "empty-project").mkdir()  # a project folder alone is not listed
    write_profiles(store_root, {"lab": {"sif": str(sif), "work": str(work)}})
    monkeypatch.setenv("PATH", f"{_fake_cluster(tmp_path)}:{os.environ['PATH']}")

    result = _config("--check")

    assert result.exit_code == 0, result.output
    assert f"2 folder(s) left in {work}" in result.output
    assert "proj/2026-12-21_14-20-03_7c01de" in result.output
    assert ".fetch/2026-12-21_15-00-00" in result.output
    assert "empty-project" not in result.output
    assert "Profile 'lab' is ready." in result.output


def test_check_lists_each_problem(store_root, tmp_path, monkeypatch):
    write_profiles(store_root, {"lab": {"sif": str(tmp_path / "nowhere")}})
    monkeypatch.setenv("PATH", _fake_cluster(tmp_path, missing=["singularity"]))

    result = _config("--check", "--hpc", "lab")

    assert result.exit_code == 1
    assert "Profile 'lab' is not ready:" in result.output
    assert "no 'work'" in result.output
    assert "command not found on the cluster: singularity" in result.output
    assert f"no folder {tmp_path / 'nowhere'} on the cluster" in result.output


#: A fake Slurm that runs a job at once, and a singularity that runs its command
#: here: `singularity exec --cleanenv --bind FOLDER IMAGE command...`.
_RUNS_JOBS = {
    "sbatch": """\
job=${@: -1}; dir=$(dirname "$job"); echo "$@" >> "$FAKE/sent"
bash "$job" > "$dir/slurm.out" 2> "$dir/slurm.err"
[ $? = 0 ] && echo COMPLETED > "$FAKE/state" || echo FAILED > "$FAKE/state"
echo 7""",
    "squeue": "true",
    "sacct": 'echo "7|$(cat "$FAKE/state")|node-a|2|0:0|||"',
    "singularity": 'shift 5; "$@"',
}


@pytest.fixture
def job_cluster(store_root, tmp_path, monkeypatch):
    """A profile whose fake cluster runs jobs; its folder of fake commands."""
    sif = tmp_path / "cluster" / "sif"
    make_image(sif, "eos9p57")
    work = tmp_path / "cluster" / "work"
    write_profiles(store_root, {"lab": {"sif": str(sif), "work": str(work)}})
    bin_ = Path(_fake_cluster(tmp_path))
    for name, body in _RUNS_JOBS.items():
        (bin_ / name).write_text(f"#!/bin/bash\n{body}\n")
    monkeypatch.setenv("FAKE", str(tmp_path))
    monkeypatch.setattr("tempfile.tempdir", str(tmp_path))  # a failed job's logs stay
    monkeypatch.setenv("PATH", f"{bin_}:{os.environ['PATH']}")
    return bin_


def test_check_job_runs_an_image_on_a_node_and_leaves_nothing(job_cluster, tmp_path):
    result = _config("--check", "--job")

    assert result.exit_code == 0, result.output
    assert "Node node-a sees sif and work and runs eos9p57_v1.sif." in result.output
    assert "Profile 'lab' is ready." in result.output
    assert len((tmp_path / "sent").read_text().splitlines()) == 1
    assert not list((tmp_path / "cluster" / "work" / ".check").iterdir())


def test_check_job_says_what_the_node_could_not_do(job_cluster, tmp_path):
    (job_cluster / "singularity").write_text(
        "#!/bin/bash\necho 'FATAL: no \"setuid\", sorry' >&2\nexit 255\n"
    )

    result = _config("--check", "--job")

    assert result.exit_code == 1
    assert "Profile 'lab' is not ready:" in result.output
    assert "on node node-a: singularity could not run" in result.output
    assert "FATAL: no  setuid , sorry" in result.output
    assert "is ready." not in result.output


def test_check_job_that_fails_shows_its_log(job_cluster):
    body = (job_cluster / "sbatch").read_text()
    (job_cluster / "sbatch").write_text(
        body.replace('bash "$job"', "(echo boom >&2; exit 1)")
    )

    result = _config("--check", "--job")

    assert result.exit_code == 1
    assert "the job failed: check: Slurm job 7 ended FAILED on node-a" in result.output
    assert "boom" in result.output


def test_job_goes_with_check_on_a_cluster(store_root):
    for args in (["--job"], ["--check", "--job", "--local"]):
        result = _config(*args)
        assert result.exit_code == 1
        assert "--job goes with --check" in result.output


def test_check_without_a_profile_says_so(store_root):
    result = _config("--check")

    assert result.exit_code == 1
    assert "no cluster profile" in result.output


@pytest.mark.parametrize("name", sorted(cli.commands))
def test_each_command_is_described_in_one_paragraph(name):
    # details belong in the README and docs/, not in --help
    assert "\n\n" not in (cli.commands[name].help or "").strip()


def _local_bin(tmp_path, names):
    bin_ = tmp_path / "local-bin"
    bin_.mkdir()
    for name in names:
        (bin_ / name).write_text("#!/bin/bash\n")
        (bin_ / name).chmod(0o755)
    return str(bin_)


def test_check_local_says_this_machine_is_ready(store_root, tmp_path, monkeypatch):
    folder = tmp_path / "disk" / "sif"
    write_profiles(store_root, {}, sif=str(folder))
    path = _local_bin(tmp_path, ["singularity", "curl", "sha256sum"])
    monkeypatch.setenv("PATH", path)

    result = _config("--check", "--local")

    assert result.exit_code == 0, result.output
    assert f"0 image(s) in {folder}" in result.output
    assert "ready for --local runs" in result.output
    assert folder.is_dir()


def test_check_local_names_what_is_missing(store_root, tmp_path, monkeypatch):
    monkeypatch.setenv("PATH", _local_bin(tmp_path, ["curl", "sha256sum"]))

    result = _config("--check", "--local")

    assert result.exit_code == 1
    assert "singularity (Apptainer provides it)" in result.output


def test_local_and_hpc_together_are_refused(store_root):
    result = _config("--check", "--local", "--hpc", "lab")

    assert result.exit_code == 1
    assert "not both" in result.output
