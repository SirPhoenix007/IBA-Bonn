"""Compile and run RADIAL's DHFS program and read its output."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import re
import shutil
import subprocess

import numpy as np
from scipy.integrate import simpson

from configurations import LETTERS, electron_count, label, validate

_OUTPUTS = ("dhfs.dat", "rwavefcts.dat", "potden.dat", "dhfsplot.gnu")

# Transient files produced/consumed by the Fortran executable.  The Python
# exports (state.json, potential.csv, wavefunctions/*.csv) are kept instead.
_TRANSIENT_FILES = ("DHFS.in", *_OUTPUTS, "dhfs_stdout.txt")


def cleanup_dhfs_files(directory: Path) -> None:
    """Remove raw DHFS input/output after the Python exports are complete."""
    for name in _TRANSIENT_FILES:
        (directory / name).unlink(missing_ok=True)


@dataclass
class Orbital:
    n: int
    l: int
    two_j: int
    occupation: float
    energy_eh: float
    r: np.ndarray
    p: np.ndarray
    q: np.ndarray

    @property
    def key(self):
        return (self.n, self.l, self.two_j)

    @property
    def kappa(self):
        j_plus = self.two_j == 2 * self.l + 1
        return -(self.l + 1) if j_plus else self.l

    @property
    def j(self):
        return self.two_j / 2.0

    @property
    def label(self):
        return label(self.key)

    @property
    def norm(self):
        return float(simpson(self.p**2 + self.q**2, x=self.r))

    @property
    def nodes(self):
        """Sign changes of the large component, ignoring the numerical tail."""
        p = self.p[np.abs(self.p) > 1e-4 * np.abs(self.p).max()]
        return int(np.count_nonzero(np.diff(np.signbit(p))))


@dataclass
class SCFResult:
    z: int
    config: dict
    orbitals: dict              # (n,l,2j) -> Orbital
    total_energy_eh: float      # total electronic energy (negative)
    directory: Path


def compile_dhfs(source_dir: Path, build_dir: Path) -> Path:
    if shutil.which("gfortran") is None:
        raise RuntimeError("gfortran was not found. Install gfortran to compile RADIAL.")
    build_dir.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source_dir.parent / "radial.f", build_dir / "radial.f")
    for name in ("DHFS.f", "elemnt.f"):
        shutil.copy2(source_dir / name, build_dir / name)
    exe = build_dir / "dhfs"
    proc = subprocess.run(
        ["gfortran", "-O2", "-ffixed-line-length-none", "-o", str(exe), "DHFS.f"],
        cwd=build_dir, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f"Compilation of DHFS.f failed:\n{proc.stderr[-3000:]}")
    return exe


def dhfs_input(z, symbol, name, mass, config, alpha, rmax, nr) -> str:
    title = f"{name}, Z={z}, {electron_count(config):g} electrons."
    lines = [
        f"C1 ({title[:60]:60s})  Title",
        f"C2 ({symbol:2s},{z:3d},{len(config):3d})       Chemical symbol, atomic number Z, number of shells",
    ]
    for n, l, two_j in sorted(config):
        lines.append(f"C3 ({n:2d},{l:2d},{two_j:2d},{config[(n, l, two_j)]:6.3f})"
                     f"                         n, l, 2j, occupation number")
    lines += [
        f"C4 ({mass:9.4f})                                 Aw (atomic weight, g/mol)",
        f"C5 ({alpha:9.4f})          Exchange parameter (1.5, Slater; 1.0, Kohn-Sham)",
        f"C6 ({rmax:9.4f})             RN, outer radius; -Rws for Wigner-Seitz atoms",
        f"C7 ({nr:4d},Eh)        Number of radial grid points, energy unit (Eh or Ry)",
    ]
    return "\n".join(lines) + "\n"


def _fortran_float(text: str) -> float:
    """Fortran drops the 'E' for three-digit exponents, e.g. 1.234567-100."""
    try:
        return float(text)
    except ValueError:
        return float(re.sub(r"(?<=[\d.])([+-]\d{3})$", r"E\1", text))


def read_wavefunctions(path: Path) -> dict:
    """rwavefcts.dat -> {(n,l,2j): (energy, r, P, Q)}."""
    header = re.compile(r"^#\s+\d+\s+Shell:\s+(\d+)([spdfghik])\s*(\d+)/2(?:,|\s|$)")
    energy_re = re.compile(r"Eigenvalue\s*=\s*([-+0-9.Ee]+)\s*Eh")
    blocks: dict = {}
    current = None
    for line in path.read_text().splitlines():
        m = header.match(line)
        if m:
            key = (int(m.group(1)), LETTERS.index(m.group(2)), int(m.group(3)))
            current = blocks[key] = {"energy": None, "rows": []}
        elif current is None or not line.strip():
            continue
        elif line.startswith("#"):
            em = energy_re.search(line)
            if em:
                current["energy"] = float(em.group(1))
        else:
            current["rows"].append([_fortran_float(v) for v in line.split()[:3]])
    out = {}
    for key, block in blocks.items():
        if block["energy"] is None or not block["rows"]:
            raise RuntimeError(f"Incomplete wavefunction block for {label(key)} in {path}")
        a = np.asarray(block["rows"])
        out[key] = (block["energy"], a[:, 0], a[:, 1], a[:, 2])
    return out


def _check_log(log: str, rundir: Path):
    """DHFS exits with status 0 after STOP and ignores DBOUND error flags."""
    if "Self-consistent calculation completed" not in log:
        raise RuntimeError(f"DHFS did not finish; inspect {rundir / 'dhfs_stdout.txt'}")
    # Errors during early iterations can heal; errors after the last one cannot.
    tail = log[log.rfind("NITER ="):]
    if "Error" in tail and "in DBOUND" in tail:
        raise RuntimeError(f"A bound orbital failed to converge; inspect {rundir / 'dhfs_stdout.txt'}")


def run_dhfs(exe: Path, z, symbol, name, mass, config, rundir: Path,
             alpha=1.5, rmax=75.0, nr=1200) -> SCFResult:
    validate(config, z)
    if not 200 < nr <= 5000:
        raise ValueError("Grid points must be in 201..5000 (DHFS silently uses 5000 otherwise).")
    if rmax < 75.0:
        raise ValueError("rmax must be at least 75 a0 (DHFS silently enlarges smaller values).")
    if alpha < 0:
        raise ValueError("alpha must not be negative.")
    rundir.mkdir(parents=True, exist_ok=True)
    for stale in _OUTPUTS:
        (rundir / stale).unlink(missing_ok=True)
    text = dhfs_input(z, symbol, name, mass, config, alpha, rmax, nr)
    (rundir / "DHFS.in").write_text(text)
    run = subprocess.run([str(exe)], input=text, cwd=rundir, capture_output=True, text=True)
    log = run.stdout + run.stderr
    (rundir / "dhfs_stdout.txt").write_text(log)
    if run.returncode != 0:
        raise RuntimeError(f"RADIAL DHFS failed; inspect {rundir / 'dhfs_stdout.txt'}")
    _check_log(log, rundir)

    raw = read_wavefunctions(rundir / "rwavefcts.dat")
    orbitals = {}
    for key, occ in config.items():
        if key not in raw:
            raise RuntimeError(f"{label(key)} missing from DHFS output in {rundir}")
        e, r, p, q = raw[key]
        orb = Orbital(*key, occ, e, r, p, q)
        expected = key[0] - key[1] - 1
        if len(r) != nr or e >= 0 or abs(orb.norm - 1) > 0.01 or orb.nodes != expected:
            raise RuntimeError(
                f"Unreliable orbital {label(key)} in {rundir}: {len(r)} points, E={e:g} Eh, "
                f"norm={orb.norm:.4f}, nodes={orb.nodes} (expected {expected}).")
        orbitals[key] = orb

    m = re.search(r"Total binding energy =\s*([-+0-9.E]+)\s*Eh", (rundir / "dhfs.dat").read_text())
    if not m:
        raise RuntimeError(f"Total energy missing from {rundir / 'dhfs.dat'}")
    return SCFResult(z, dict(config), orbitals, float(m.group(1)), rundir)
