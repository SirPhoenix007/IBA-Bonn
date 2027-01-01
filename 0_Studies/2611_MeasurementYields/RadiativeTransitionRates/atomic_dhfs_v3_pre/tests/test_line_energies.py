import shutil

import pytest

import atomic_transitions as at
import line_energies

needs_fortran = pytest.mark.skipif(shutil.which("gfortran") is None, reason="gfortran not installed")


def test_level_names():
    assert [line_energies.level_name(*k) for k in
            [(1, 0, 1), (2, 0, 1), (2, 1, 1), (2, 1, 3), (3, 2, 5)]] == ["K", "L1", "L2", "L3", "M5"]


@needs_fortran
@pytest.mark.parametrize("source", ["xraylib", "xraydb"])
def test_tabulated_energy_is_used_in_rate(source, tmp_path):
    pytest.importorskip(source)
    atom = at.Atom(26, workdir=tmp_path, quiet=True)
    plain = {t["from"]: t for t in at.calculate(26, "K", atom=atom)["transitions"]}["2p3/2"]
    table = {t["from"]: t for t in
             at.calculate(26, "K", atom=atom, energy_source=source)["transitions"]}["2p3/2"]
    assert table["energy_source"] == source
    assert table["photon_energy_eV"] == pytest.approx(6404, abs=3)
    assert table["photon_energy_calculated_eV"] == pytest.approx(plain["photon_energy_eV"])
    assert table["einstein_A_vacancy_at_calculated_energy_s-1"] == pytest.approx(
        plain["einstein_A_vacancy_s-1"])
    ratio = table["photon_energy_eV"] / plain["photon_energy_eV"]
    assert table["einstein_A_vacancy_s-1"] / plain["einstein_A_vacancy_s-1"] == pytest.approx(
        ratio**3, rel=2e-3)


def test_tabulated_energy_rejected_for_ions(tmp_path):
    with pytest.raises(ValueError, match="neutral"):
        at.calculate(26, "K", charge=2, energy_source="xraylib", workdir=tmp_path)
