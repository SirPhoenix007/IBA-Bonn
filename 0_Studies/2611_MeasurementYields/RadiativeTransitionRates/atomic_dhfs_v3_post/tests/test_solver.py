"""Tests that compile and run DHFS (need gfortran)."""
import json
from pathlib import Path
import shutil

import numpy as np
import pytest

import atomic_transitions as at
import configurations as cfg
import matrix_elements as me

pytestmark = pytest.mark.skipif(shutil.which("gfortran") is None, reason="gfortran not installed")


@pytest.fixture(scope="module")
def argon(tmp_path_factory):
    return at.Atom(18, workdir=tmp_path_factory.mktemp("ar"), quiet=True)


def test_one_electron_eigenvalues_and_empty_shells(tmp_path):
    atom = at.Atom(26, workdir=tmp_path, quiet=True)
    atom.mass = 0.0                                # point nucleus
    scf = atom.scf(cfg.build_configuration(26, config="1s1/2=0 2p3/2=1"), "h")
    c, za = 1 / me.ALPHA_FS, 26 * me.ALPHA_FS
    exact = c * c * (np.sqrt(1 - za * za) - 1)
    assert scf.orbitals[(1, 0, 1)].energy_eh == pytest.approx(exact, rel=1e-6)


def test_gauges_agree_for_frozen_orbitals(argon):
    for line in at.calculate(18, "K", atom=argon)["transitions"]:
        by_op = line["einstein_A_vacancy_by_operator_s-1"]
        assert by_op["retarded-velocity"] == pytest.approx(by_op["retarded-length"], rel=1e-5)


def test_relaxed_and_frozen_are_different_models(argon):
    result = at.compare(18, "K", atom=argon)
    assert result["rows"]
    for row in result["rows"]:
        assert row["S_relaxed_au"] != pytest.approx(row["S_frozen_au"], rel=1e-4)
        assert row["energy_shift_eV"] > 0
        assert 0 < row["spectator_overlap_factor"] <= 1
    states = argon.run_dir / "states"
    initial = json.loads((states / "hole_1s1_2" / "state.json").read_text())
    final = json.loads((states / "hole_2p3_2" / "state.json").read_text())
    assert initial["electrons"] == final["electrons"] == 17
    assert initial["configuration"]["1s1/2"] == 1
    assert final["configuration"]["1s1/2"] == 2


def test_vacancy_rate_counts_donor_electrons(argon):
    line = {t["from"]: t for t in at.calculate(18, "K", atom=argon)["transitions"]}["2p3/2"]
    assert line["einstein_A_vacancy_s-1"] == pytest.approx(2 * line["einstein_A_s-1"])


def test_command_line(tmp_path, capsys):
    at.main(["Al", "K", "--workdir", str(tmp_path), "--compare"])
    (run,) = (tmp_path / "wavefunctions" / "Al").iterdir()
    for name in ("comparison.csv", "transitions.json", "manifest.json", "orbital_files.json"):
        assert (run / name).exists()
    at.main(["Fe", "--scf-only", "--charge", "8", "--workdir", str(tmp_path / "ion")])
    (run,) = (tmp_path / "ion" / "wavefunctions" / "Fe").iterdir()
    assert (run / "manifest.json").exists() and not list(run.glob("*.csv"))
    state = json.loads((run / "states/reference/state.json").read_text())
    assert state["charge"] == pytest.approx(8)
    assert (run / "states/reference/potential.csv").exists()
    at.main(["H", "--scf-only", "--workdir", str(tmp_path / "h")])
    at.main(["Fe", "K", "--config", "1s1/2=1 2p3/2=1", "--orbitals", "relaxed",
             "--workdir", str(tmp_path / "he_like")])
    capsys.readouterr()
    with pytest.raises(SystemExit) as error:
        at.main(["H", "L3", "--workdir", str(tmp_path / "bad")])
    assert error.value.code == 1


def test_runs_never_overwrite_each_other(tmp_path):
    for _ in range(2):
        at.main(["Al", "K", "--workdir", str(tmp_path)])
    runs = sorted((tmp_path / "wavefunctions" / "Al").iterdir())
    assert len(runs) == 2
    assert all((run / "transitions.json").exists() for run in runs)
    atom = at.Atom(13, workdir=tmp_path, quiet=True)
    first = at.calculate(13, "K", atom=atom)["run_directory"]
    assert at.calculate(13, "K", atom=atom)["run_directory"] == first
    assert at.calculate(13, "K", atom=atom, charge=1)["run_directory"] != first


def test_orbital_file_index(tmp_path):
    frozen = at.calculate(13, "K", workdir=tmp_path, quiet=True)
    full = at.compare(13, "K", workdir=tmp_path, quiet=True)["models"]["frozen"]
    for result in (frozen, full):
        run = Path(result["run_directory"])
        assert not list(run.glob("*.csv"))
        for entry in json.loads((run / "manifest.json").read_text())["files"]:
            assert (run / entry["file"]).is_file()
    # the index is complete once all of compare's runs are done
    run = Path(full["run_directory"])
    index = json.loads((run / "orbital_files.json").read_text())
    assert set(index["orbitals_used_in_this_run"]) == set(at.ORBITAL_CHOICES)
    for line in index["transitions"]:
        for setup in line["setups"].values():
            assert setup["available"]
            assert (run / setup["donor_file"]).is_file()
            assert (run / setup["vacancy_file"]).is_file()
    only = json.loads((Path(frozen["run_directory"]) / "orbital_files.json").read_text())
    for line in only["transitions"]:
        assert [k for k, v in line["setups"].items() if v["available"]] == ["frozen"]
    kalpha = next(x for x in index["transitions"] if x["from"] == "2p3/2")["setups"]
    assert kalpha["relaxed"]["donor_file"] == "states/hole_1s1_2/wavefunctions/Al_2p3_2.csv"
    assert kalpha["relaxed"]["vacancy_file"] == "states/hole_2p3_2/wavefunctions/Al_1s1_2.csv"
