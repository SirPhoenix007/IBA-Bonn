"""
General bound-bound E1 radiative transitions using RADIAL's DHFS program.

Supports statistical or explicit relativistic jj occupations, neutral or
initial-hole DHFS potentials, and a user-selected nuclear mass model.
"""
from __future__ import annotations
import argparse
from dataclasses import dataclass
from pathlib import Path
import re
import subprocess
import shutil
import json
import datetime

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


def _neutral_configuration(z: int, occupation_model: str = "statistical"):
    """Build relativistic subshell occupations from mendeleev's neutral configuration.

    statistical: distribute each non-relativistic l-shell over j=l±1/2
                 in proportion to the jj degeneracies (spherical average).
    low-j-first: retain the legacy sequential filling approximation.
    """
    el = element(z)
    conf = str(el.econf)
    entries, expanded = _parse_electron_configuration(conf)
    total = sum(entries.values())
    if not entries or abs(total - z) > 1e-8:
        raise ValueError(
            f"Could not parse mendeleev configuration for Z={z}: {conf!r}; "
            f"expanded={expanded!r}; parsed {total:g} electrons"
        )
    if occupation_model not in {"statistical", "low-j-first"}:
        raise ValueError("occupation_model must be 'statistical' or 'low-j-first'")
    shells = []
    for (n, l), occ in sorted(entries.items()):
        if l == 0:
            shells.append((n, l, 1, occ))
            continue
        low_cap, high_cap = float(2*l), float(2*l+2)
        if occupation_model == "statistical":
            low = occ * low_cap / (low_cap + high_cap)
            high = occ * high_cap / (low_cap + high_cap)
        else:
            low = min(occ, low_cap)
            high = max(0.0, occ-low_cap)
        if low > 1e-10:
            shells.append((n, l, 2*l-1, low))
        if high > 1e-10:
            shells.append((n, l, 2*l+1, high))
    return el, shells


def _load_explicit_configuration(path: str | Path, z: int):
    """Read explicit jj occupations from JSON.

    Accepted forms: a list of {n,l,two_j,occupation} records, or an object
    containing that list under the key 'occupations'.
    """
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    records = data.get("occupations") if isinstance(data, dict) else data
    if not isinstance(records, list) or not records:
        raise ValueError("Explicit configuration JSON must contain a non-empty 'occupations' list.")
    merged = {}
    for item in records:
        try:
            n, l, two_j = int(item["n"]), int(item["l"]), int(item["two_j"])
            occ = float(item["occupation"])
        except (KeyError, TypeError, ValueError) as exc:
            raise ValueError("Each explicit occupation needs n, l, two_j, occupation.") from exc
        if n < 1 or l < 0 or l >= len(LETTERS) or n <= l:
            raise ValueError(f"Invalid n,l values in explicit configuration: {(n,l)}")
        expected = 1 if l == 0 else (2*l-1, 2*l+1)
        if (l == 0 and two_j != 1) or (l > 0 and two_j not in expected):
            raise ValueError(f"Invalid 2j={two_j} for l={l}.")
        capacity = two_j + 1
        if not np.isfinite(occ) or occ < 0 or occ > capacity + 1e-8:
            raise ValueError(f"Occupation {occ} exceeds capacity {capacity} for {(n,l,two_j)}.")
        key = (n,l,two_j)
        merged[key] = merged.get(key, 0.0) + occ
    shells = [(n,l,tj,occ) for (n,l,tj),occ in sorted(merged.items())]
    for n,l,tj,occ in shells:
        if occ > tj + 1 + 1e-8:
            raise ValueError(f"Combined occupation exceeds capacity for {(n,l,tj)}.")
    total = sum(x[3] for x in shells)
    if abs(total-z) > 1e-6:
        raise ValueError(f"Explicit configuration has {total:g} electrons; neutral Z={z}.")
    return element(z), shells


def _apply_vacancy_hole(shells, target):
    """Return a copy with one electron removed from the requested subshell."""
    out = list(shells)
    found = False
    for i, (n,l,tj,occ) in enumerate(out):
        if (n,l,tj) == target:
            if occ < 1.0 - 1e-8:
                raise ValueError("The requested vacancy subshell contains fewer than one electron.")
            out[i] = (n,l,tj,occ-1.0)
            found = True
            break
    if not found:
        raise ValueError("The requested vacancy subshell is absent from the configuration.")
    return out


def _dhfs_input(el, shells, alpha=1.5, rmax=75.0, nr=1200,
                nuclear_mass=None, configuration_label="neutral atom"):
    z = int(el.atomic_number)
    sym = el.symbol
    mass = float(el.atomic_weight if nuclear_mass is None else nuclear_mass)
    if mass < 0:
        raise ValueError("nuclear_mass must be non-negative; use 0 for a point nucleus.")
    # DHFS reads F9.6. Preserve as many decimals as fit, including heavy
    # elements whose three-digit masses leave room for five decimal places.
    integer_digits = len(str(int(mass))) if mass >= 1 else 1
    mass_decimals = max(0, 8 - integer_digits)
    mass_field = f"{mass:.{mass_decimals}f}"
    if len(mass_field) > 9:
        raise ValueError("Nuclear mass does not fit RADIAL's F9.6 input field.")
    title = f"{el.name}, Z={z}. {configuration_label}."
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
        f"C4 ({mass_field:>9s}, 0)                               Aw (atomic weight, g/mol)",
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
              nr=1200, occupation_model="statistical", configuration_file=None,
              potential="neutral", nuclear_mass=None, current_datetime='0'):
    vacancy = vacancy.upper().strip()
    if vacancy not in VACANCIES:
        raise ValueError(f"Vacancy must be one of {', '.join(VACANCIES)}")
    if not 1 <= int(z) <= 118:
        raise ValueError("Atomic number must be between 1 and 118.")

    if configuration_file:
        _progress(f"Reading explicit jj configuration from {configuration_file}...")
        el, neutral_shells = _load_explicit_configuration(configuration_file, int(z))
        occupation_label = f"explicit configuration ({configuration_file})"
    else:
        _progress(f"Reading neutral electron configuration for Z={int(z)}...")
        el, neutral_shells = _neutral_configuration(int(z), occupation_model)
        occupation_label = f"mendeleev + {occupation_model} jj occupation model"
    shells = list(neutral_shells)
    _progress(f"Configuration loaded for {el.name}: {len(shells)} relativistic subshells.")
    if potential not in {"neutral", "initial-hole"}:
        raise ValueError("potential must be 'neutral' or 'initial-hole'.")
    if len(shells) > 50:
        raise ValueError("RADIAL DHFS supports at most 50 relativistic subshells in this build.")
    target = VACANCIES[vacancy]
    occ_map = {(n,l,tj): occ for n,l,tj,occ in shells}
    if target not in occ_map:
        raise ValueError(f"{vacancy} subshell is not present in the neutral configuration.")
    if occ_map[target] < 1.0 - 1e-8:
        raise ValueError(f"{vacancy} subshell has fewer than one electron in this configuration.")
    if potential == "initial-hole":
        shells = _apply_vacancy_hole(shells, target)
        occ_map = {(n,l,tj): occ for n,l,tj,occ in shells}

    work = Path(workdir).resolve()
    work.mkdir(parents=True, exist_ok=True)
    source = Path(radial_dir).resolve()
    _progress("Compiling RADIAL DHFS Fortran program...")
    exe = _compile_dhfs(source, work)
    config_label = "neutral atom" if potential == "neutral" else f"initial vacancy {vacancy} (N-1)"
    _progress(f"Preparing {config_label} DHFS input...")
    (work / "DHFS.in").write_text(
        _dhfs_input(el, shells, alpha, rmax, nr, nuclear_mass, config_label)
    )
    _progress(f"Running self-consistent DHFS calculation ({config_label}, grid={nr}, alpha={alpha:g})...")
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

    
    wavefunction_dir = work / f"wavefunctions/{element(int(z)).symbol}/{current_datetime}"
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
        "model": f"RADIAL DHFS; potential={potential}; alpha={alpha:g}",
        "occupation_model": occupation_label,
        "potential_configuration": config_label,
        "electron_count_in_potential": sum(x[3] for x in shells),
        "nuclear_mass_g_mol": float(el.atomic_weight if nuclear_mass is None else nuclear_mass),
        "nuclear_model": "finite Fermi nucleus" if (el.atomic_weight if nuclear_mass is None else nuclear_mass) > 0.5 else "point nucleus",
        "warning": (
            "Neutral-atom potential: the vacancy is not removed from the DHFS occupations."
            if potential == "neutral" else
            "Initial-hole DHFS potential: one electron was removed from the target subshell. "
            "This is not a fully relaxed transition calculation; no separate final-hole "
            "potential or total-energy difference is calculated."
        ),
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
    ap.add_argument("--alpha", type=float, default=1.5,
                    help="RADIAL exchange parameter: 1.5 Slater, 1.0 Kohn-Sham")
    ap.add_argument("--grid", type=int, default=1200, help="Number of radial grid points")
    ap.add_argument("--rmax", type=float, default=75.0, help="Outer radial boundary in Bohr radii")
    ap.add_argument("--occupation-model", choices=["statistical", "low-j-first"],
                    default="statistical",
                    help="How non-relativistic open shells are split into jj subshells")
    ap.add_argument("--configuration-file",
                    help="JSON file with explicit relativistic jj occupations; overrides mendeleev")
    ap.add_argument("--potential", choices=["neutral", "initial-hole"], default="neutral",
                    help="Use neutral DHFS or recalculate with one electron removed from the vacancy subshell")
    ap.add_argument("--nuclear-mass", type=float, default=None,
                    help="Nuclear mass/atomic weight input in g/mol; 0 selects a point nucleus")
    args = ap.parse_args()
    try:
        z = int(args.element)
    except ValueError:
        z = int(element(args.element).atomic_number)
    _progress("Starting bound-bound E1 transition calculation.")
    current_datetime = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    
    result = calculate(
        z, args.vacancy, args.radial_dir, args.workdir,
        alpha=args.alpha, rmax=args.rmax, nr=args.grid,
        occupation_model=args.occupation_model,
        configuration_file=args.configuration_file,
        potential=args.potential, nuclear_mass=args.nuclear_mass,
        current_datetime=current_datetime
    )
    print(f"{result['element']} ({result['symbol']}), Z={z}; vacancy {args.vacancy}")
    print(result["model"])
    print(result["warning"])
    print(f"{'Transition':14s} {'Energy (eV)':>14s} {'A (s^-1)':>15s} {'S (a.u.)':>14s}")
    for t in result["transitions"]:
        print(f"{t['from']+' -> '+t['to']:14s} {t['photon_energy_eV']:14.6f} "
              f"{t['einstein_A_s-1']:15.6e} {t['line_strength_au']:14.6e}")
    (Path(args.workdir)/f"wavefunctions/{element(int(z)).symbol}/{current_datetime}/transitions.json").write_text(json.dumps(result, indent=2))
    print(f"\nFull results: {Path(args.workdir)/f"wavefunctions/{element(int(z)).symbol}/{current_datetime}/transitions.json"}")
    print(f"Radial orbitals: {Path(args.workdir) / f"wavefunctions/{element(int(z)).symbol}/{current_datetime}"}")
    print(f"Exported {result['number_of_exported_orbitals']} orbitals as CSV (r, P, Q).")
    _progress("All calculations and exports completed successfully.")


if __name__ == "__main__":
    main()
