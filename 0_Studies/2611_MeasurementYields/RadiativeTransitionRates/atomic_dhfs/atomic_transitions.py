"""
General bound-bound E1 radiative transitions using RADIAL's DHFS program.

The DHFS potential is generated for the neutral ground-state atom. A specified
vacancy is treated as the final state of the radiative transition; it is NOT
removed from the self-consistent DHFS configuration in this first version.
"""
from __future__ import annotations
import argparse
from dataclasses import dataclass
from pathlib import Path
import re
import subprocess
import shutil
import json

import numpy as np
from mendeleev import element
from sympy.physics.wigner import wigner_3j

HARTREE_EV = 27.211386245988
ALPHA_FS = 7.2973525693e-3
ATOMIC_TIME_S = 2.4188843265864e-17
C_LIGHT_AU = 1.0 / ALPHA_FS


def _integrate_trapezoid(y, x):
    """Trapezoidal integration compatible with NumPy 1.x and 2.x."""
    integrate = getattr(np, "trapezoid", None)
    if integrate is None:
        integrate = np.trapz
    return float(integrate(y, x))

VACANCIES = {
    "K":  (1, 0, 1),
    "L1": (2, 0, 1), "L2": (2, 1, 1), "L3": (2, 1, 3),
    "M1": (3, 0, 1), "M2": (3, 1, 1), "M3": (3, 1, 3),
    "M4": (3, 2, 3), "M5": (3, 2, 5),
}
LETTERS = "spdfghik"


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
    def j(self):
        return self.two_j / 2.0

    @property
    def label(self):
        return f"{self.n}{LETTERS[self.l]}{self.two_j}/2"


def _expand_noble_gas_notation(conf: str, _seen=None) -> str:
    """Expand [He], [Ne], ... recursively in a mendeleev configuration."""
    if _seen is None:
        _seen = set()
    conf = str(conf).strip()
    match = re.match(r"^\[([A-Z][a-z]?)\]\s*(.*)$", conf)
    if not match:
        return conf
    symbol, remainder = match.groups()
    if symbol in _seen:
        raise ValueError(f"Recursive noble-gas core in configuration: {conf!r}")
    core = element(symbol)
    expanded_core = _expand_noble_gas_notation(str(core.econf), _seen | {symbol})
    return (expanded_core + " " + remainder).strip()


def _parse_electron_configuration(conf: str):
    """Parse configurations such as '[Kr] 4d10 5s2 5p6.4f14 5d10 6s'.

    Periods and whitespace are treated as subshell separators. An omitted
    occupation (e.g. '6s') means one electron, as in mendeleev's output.
    """
    expanded = _expand_noble_gas_notation(conf)
    entries = {}
    tokens = re.findall(r"(\d+)\s*([spdfghik])\s*(\d*)", expanded)
    # Reject unparsed non-separator text rather than silently dropping it.
    residue = re.sub(r"\d+\s*[spdfghik]\s*\d*", "", expanded)
    residue = re.sub(r"[.\s]+", "", residue)
    if residue:
        raise ValueError(f"Unrecognized text in electron configuration: {residue!r}")
    for n_text, letter, occ_text in tokens:
        n, l = int(n_text), LETTERS.index(letter)
        occ = float(occ_text) if occ_text else 1.0
        key = (n, l)
        entries[key] = entries.get(key, 0.0) + occ
    return entries, expanded


def _neutral_configuration(z: int):
    """Read and parse the neutral ground-state configuration from mendeleev."""
    el = element(z)
    conf = str(el.econf)
    entries, expanded = _parse_electron_configuration(conf)
    total = sum(entries.values())
    if not entries or abs(total - z) > 1e-8:
        raise ValueError(
            f"Could not parse mendeleev configuration for Z={z}: {conf!r}; "
            f"expanded={expanded!r}; parsed {total:g} electrons"
        )
    shells = []
    # Split each non-relativistic l-shell into j=l-1/2 then j=l+1/2.
    # This is the jj-subshell ordering used by RADIAL's DHFS input.
    for (n, l), occ in sorted(entries.items()):
        if l == 0:
            shells.append((n, l, 1, occ))
        else:
            low_cap = float(2*l)       # 2j+1 for j=l-1/2
            low = min(occ, low_cap)
            high = max(0.0, occ-low_cap)
            if low > 1e-10:
                shells.append((n, l, 2*l-1, low))
            if high > 1e-10:
                shells.append((n, l, 2*l+1, high))
    return el, shells


def _dhfs_input(el, shells, alpha=1.5, rmax=75.0, nr=1200):
    z = int(el.atomic_number)
    sym = el.symbol
    mass = float(el.atomic_weight)
    title = f"{el.name}, Z={z}. Neutral atom."
    lines = [
        f"C1 ({title[:60]:60s})  Title",
        f"C2 ({sym:2s},{z:3d},{len(shells):3d})       Chemical symbol, atomic number Z, number of shells",
    ]
    total = 0.0
    for n, l, two_j, occ in shells:
        total += occ
        lines.append(
            f"C3 ({n:2d},{l:2d},{two_j:2d},{occ:6.3f})"
            f"{int(round(total)):4d}                     n, l, 2j, occupation number"
        )
    lines += [
        f"C4 ({mass:9.4f})                                 Aw (atomic weight, g/mol)",
        f"C5 ({alpha:9.4f})          Exchange parameter (1.5, Slater; 1.0, Kohn-Sham)",
        f"C6 ({rmax:9.4f})             RN, outer radius; -Rws for Wigner-Seitz atoms",
        f"C7 ({nr:4d},Eh)        Number of radial grid points, energy unit (Eh or Ry)",
    ]
    return "\n".join(lines) + "\n"


def _compile_dhfs(source_dir: Path, workdir: Path):
    exe = workdir / "dhfs"
    src = source_dir / "DHFS.f"
    radial = source_dir.parent / "radial.f"
    if shutil.which("gfortran") is None:
        raise RuntimeError("gfortran was not found. Install gfortran to compile RADIAL.")
    # DHFS.f includes radial.f from its own directory.
    local_radial = workdir / "radial.f"
    local_source = workdir / "DHFS.f"
    local_elemnt = workdir / "elemnt.f"
    shutil.copy2(radial, local_radial)
    shutil.copy2(source_dir / "elemnt.f", local_elemnt)
    shutil.copy2(src, local_source)
    subprocess.run(
        ["gfortran", "-O2", "-ffixed-line-length-none", "-o", str(exe), str(local_source)],
        cwd=workdir, check=True, capture_output=True, text=True
    )
    return exe


def _read_wavefunctions(path: Path):
    """Parse RADIAL DHFS rwavefcts.dat into relativistic orbital records."""
    from sympy import Rational
    lines = path.read_text().splitlines()
    out = {}
    i = 0
    # RADIAL writes a six-digit shell code before the human-readable label:
    # "# 010101   Shell:  1s1/2,   n= 1, l= 0, j= 1/2".
    header = re.compile(
        r"^#\s+\d+\s+Shell:\s+(\d+)([spdfghik])\s*(\d+)/2(?:,|\s|$)"
    )
    energy_re = re.compile(r"Eigenvalue\s*=\s*([-+0-9.Ee]+)\s*Eh")
    while i < len(lines):
        m = header.match(lines[i])
        if not m:
            i += 1
            continue
        n, l, two_j = int(m.group(1)), LETTERS.index(m.group(2)), int(m.group(3))
        energy = None
        rows = []
        i += 1
        # Header/comment lines include eigenvalue and column descriptions.
        while i < len(lines) and lines[i].startswith("#"):
            em = energy_re.search(lines[i])
            if em:
                energy = float(em.group(1))
            i += 1
        # Numeric rows end at the next comment/header.
        while i < len(lines) and lines[i].strip() and not lines[i].startswith("#"):
            vals = lines[i].split()
            if len(vals) >= 3:
                try:
                    rows.append(tuple(map(float, vals[:3])))
                except ValueError:
                    pass
            i += 1
        if energy is not None and rows:
            a = np.asarray(rows)
            out[(n, l, two_j)] = (energy, a[:, 0], a[:, 1], a[:, 2])
    return out


def _orbital_filename(symbol: str, orbital: Orbital) -> str:
    """Portable filename; keep the conventional spectroscopic label in CSV metadata."""
    return f"{symbol}_{orbital.n}{LETTERS[orbital.l]}{orbital.two_j}_2.csv"


def _export_wavefunctions(orbitals: dict, symbol: str, output_dir: Path):
    """Write one CSV per bound orbital plus a machine-readable manifest."""
    output_dir.mkdir(parents=True, exist_ok=True)
    manifest = {
        "element": symbol,
        "radial_coordinate": "r in Bohr radii (a0)",
        "components": {
            "P": "large radial Dirac component",
            "Q": "small radial Dirac component",
        },
        "component_units": "a0^(-1/2)",
        "normalization": "RADIAL convention: integral_0^infinity (P(r)^2 + Q(r)^2) dr = 1 for a normalized bound orbital",
        "energy_unit": "Hartree (Eh)",
        "files": [],
    }
    for key in sorted(orbitals):
        orbital = orbitals[key]
        filename = _orbital_filename(symbol, orbital)
        data = np.column_stack((orbital.r, orbital.p, orbital.q))
        np.savetxt(
            output_dir / filename, data, delimiter=",",
            header="r_a0,P_large_a0^(-1/2),Q_small_a0^(-1/2)",
            comments="", fmt="%.12e",
        )
        norm = _integrate_trapezoid(orbital.p**2 + orbital.q**2, orbital.r)
        manifest["files"].append({
            "file": filename,
            "orbital": orbital.label,
            "n": orbital.n,
            "l": orbital.l,
            "two_j": orbital.two_j,
            "occupation": orbital.occupation,
            "eigenvalue_Eh": orbital.energy_eh,
            "radial_points": int(len(orbital.r)),
            "radial_norm_integral": norm,
        })
    (output_dir / "manifest.json").write_text(json.dumps(manifest, indent=2))
    return manifest


def _reduced_c1(jf, ji):
    # <kappa_f || C^1 || kappa_i>, with the usual spherical-tensor convention.
    from sympy import Rational
    if abs(jf-ji) > 1.0 + 1e-12:
        return 0.0
    exponent = int(round(jf + 0.5))
    value = wigner_3j(Rational(int(round(2*jf)), 2), 1,
                     Rational(int(round(2*ji)), 2),
                     Rational(-1, 2), 0, Rational(1, 2))
    return float(((-1)**exponent) * np.sqrt((2*jf+1)*(2*ji+1)) * value)

def _parity(lf, li):
    return (-1)**(lf+li)


def _progress(message: str):
    """Print a concise command-line progress message immediately."""
    print(f"[atomic-dhfs] {message}", flush=True)


def calculate(z: int, vacancy: str, radial_dir: str | Path,
              workdir: str | Path = "work", alpha=1.5, rmax=75.0,
              nr=1200):
    vacancy = vacancy.upper().strip()
    if vacancy not in VACANCIES:
        raise ValueError(f"Vacancy must be one of {', '.join(VACANCIES)}")
    if not 1 <= int(z) <= 118:
        raise ValueError("Atomic number must be between 1 and 118.")

    _progress(f"Reading neutral electron configuration for Z={int(z)}...")
    el, shells = _neutral_configuration(int(z))
    _progress(f"Configuration loaded for {el.name}: {len(shells)} relativistic subshells.")
    if len(shells) > 50:
        raise ValueError("RADIAL DHFS supports at most 50 relativistic subshells in this build.")
    target = VACANCIES[vacancy]
    occ_map = {(n,l,tj): occ for n,l,tj,occ in shells}
    if target not in occ_map:
        raise ValueError(f"{vacancy} subshell is not present in the neutral configuration.")
    if occ_map[target] <= 0:
        raise ValueError(f"{vacancy} subshell has no electrons in this configuration.")

    work = Path(workdir).resolve()
    work.mkdir(parents=True, exist_ok=True)
    source = Path(radial_dir).resolve()
    _progress("Compiling RADIAL DHFS Fortran program...")
    exe = _compile_dhfs(source, work)
    _progress("Preparing neutral-atom DHFS input...")
    (work / "DHFS.in").write_text(_dhfs_input(el, shells, alpha, rmax, nr))
    _progress(f"Running self-consistent DHFS calculation (grid={nr}, alpha={alpha:g})...")
    run = subprocess.run([str(exe)], input=(work / "DHFS.in").read_text(),
                         cwd=work, capture_output=True, text=True)
    (work / "dhfs_stdout.txt").write_text(run.stdout + run.stderr)
    if run.returncode != 0:
        raise RuntimeError(f"RADIAL DHFS failed; inspect {work / 'dhfs_stdout.txt'}")
    _progress("DHFS calculation finished; reading radial wavefunctions...")
    wf_file = work / "rwavefcts.dat"
    if not wf_file.exists():
        raise RuntimeError("DHFS did not produce rwavefcts.dat")
    raw = _read_wavefunctions(wf_file)
    orbitals = {}
    for key, occ in occ_map.items():
        if key in raw:
            e, r, p, q = raw[key]
            orbitals[key] = Orbital(*key, occ, e, r, p, q)
    if target not in orbitals:
        raise RuntimeError(f"Target orbital {target} missing from DHFS wavefunction output.")
    _progress(f"Loaded {len(orbitals)} bound orbitals.")

    wavefunction_dir = work / "wavefunctions"
    _progress(f"Exporting radial components P(r), Q(r) to {wavefunction_dir}...")
    wavefunction_manifest = _export_wavefunctions(orbitals, el.symbol, wavefunction_dir)
    _progress(f"Exported {len(wavefunction_manifest['files'])} orbital CSV files.")

    nf, lf, two_jf = target
    _progress(f"Calculating E1-allowed transitions into {vacancy}...")
    final = orbitals[target]
    results = []
    for key, initial in orbitals.items():
        if key == target or initial.occupation <= 0:
            continue
        ni, li, two_ji = key
        ji, jf = two_ji/2, two_jf/2
        # E1 requires opposite parity and |ji-jf| <= 1.
        if (li + lf) % 2 == 0 or abs(ji-jf) > 1.0:
            continue
        omega = initial.energy_eh - final.energy_eh
        if omega <= 0:
            continue
        angular = _reduced_c1(jf, ji)
        if abs(angular) < 1e-14:
            continue
        # Interpolate onto the common radial grid if necessary.
        r = final.r
        pi = np.interp(r, initial.r, initial.p, left=0.0, right=0.0)
        qi = np.interp(r, initial.r, initial.q, left=0.0, right=0.0)
        radial = _integrate_trapezoid(r * (final.p*pi + final.q*qi), r)
        reduced = angular * radial
        strength = reduced**2
        A_au = (4.0/3.0) * ALPHA_FS**3 * omega**3 * strength / (2*ji+1)
        A_s = A_au / ATOMIC_TIME_S
        results.append({
            "from": initial.label, "to": final.label,
            "donor_occupation": initial.occupation,
            "photon_energy_eV": omega*HARTREE_EV,
            "radial_integral_au": radial,
            "angular_reduced_C1": angular,
            "line_strength_au": strength,
            "oscillator_strength_absorption": (2.0/3.0) * omega * strength / (2*jf+1),
            "einstein_A_s-1": A_s,
        })
    results.sort(key=lambda x: x["photon_energy_eV"])
    _progress(f"Found {len(results)} E1-allowed emission lines.")
    return {
        "element": el.name, "symbol": el.symbol, "Z": int(z),
        "vacancy": vacancy, "vacancy_orbital": final.label,
        "model": "neutral-atom DHFS, Slater exchange alpha=1.5",
        "warning": "Vacancy is not removed from the neutral DHFS self-consistent configuration.",
        "transitions": results,
        "wavefunction_directory": str(wavefunction_dir),
        "wavefunction_manifest": str(wavefunction_dir / "manifest.json"),
        "number_of_exported_orbitals": len(wavefunction_manifest["files"]),
        "workdir": str(work),
    }


def main():
    ap = argparse.ArgumentParser(description="Bound-bound E1 transitions into a K/L/M vacancy.")
    ap.add_argument("element", help="Element symbol or atomic number, e.g. Au or 79")
    ap.add_argument("vacancy", help="K, L1-L3, or M1-M5")
    ap.add_argument("--radial-dir", default="radial/DHFS",
                    help="Directory containing RADIAL DHFS.f; radial.f is in its parent")
    ap.add_argument("--workdir", default="work")
    ap.add_argument("--alpha", type=float, default=1.5)
    ap.add_argument("--grid", type=int, default=1200)
    args = ap.parse_args()
    try:
        z = int(args.element)
    except ValueError:
        z = int(element(args.element).atomic_number)
    _progress("Starting bound-bound E1 transition calculation.")
    result = calculate(z, args.vacancy, args.radial_dir, args.workdir,
                       alpha=args.alpha, nr=args.grid)
    print(f"{result['element']} ({result['symbol']}), Z={z}; vacancy {args.vacancy}")
    print(result["model"])
    print(result["warning"])
    print(f"{'Transition':14s} {'Energy (eV)':>14s} {'A (s^-1)':>15s} {'S (a.u.)':>14s}")
    for t in result["transitions"]:
        print(f"{t['from']+' -> '+t['to']:14s} {t['photon_energy_eV']:14.6f} "
              f"{t['einstein_A_s-1']:15.6e} {t['line_strength_au']:14.6e}")
    (Path(args.workdir)/"transitions.json").write_text(json.dumps(result, indent=2))
    print(f"\nFull results: {Path(args.workdir)/'transitions.json'}")
    print(f"Radial orbitals: {Path(args.workdir) / 'wavefunctions'}")
    print(f"Exported {result['number_of_exported_orbitals']} orbitals as CSV (r, P, Q).")
    _progress("All calculations and exports completed successfully.")


if __name__ == "__main__":
    main()
