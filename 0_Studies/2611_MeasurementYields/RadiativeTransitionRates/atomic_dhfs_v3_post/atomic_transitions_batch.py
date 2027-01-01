"""
Bound-bound E1 radiative transitions using RADIAL's DHFS program.

A transition fills a vacancy v with an electron from a donor subshell d:

    reference configuration           neutral atom, ion, or custom
    initial state = reference - 1 v   (hole in the vacancy subshell)
    final state   = reference - 1 d   (hole has moved to the donor subshell)

Each state can have its own self-consistent DHFS potential.
"""
from __future__ import annotations

import argparse
import csv
import json
from datetime import datetime
from pathlib import Path

import numpy as np
from mendeleev import element

import configurations as cfg
import dhfs
import line_energies
import matrix_elements as me

HARTREE_EV = 27.211386245988
HBAR_EV_S = 6.582119569e-16
ALPHA_FS = me.ALPHA_FS
ATOMIC_TIME_S = 2.4188843265864e-17
DEFAULT_RADIAL_DIR = Path(__file__).resolve().parent / "radial" / "DHFS"

VACANCIES = {
    "K":  (1, 0, 1),
    "L1": (2, 0, 1), "L2": (2, 1, 1), "L3": (2, 1, 3),
    "M1": (3, 0, 1), "M2": (3, 1, 1), "M3": (3, 1, 3),
    "M4": (3, 2, 3), "M5": (3, 2, 5),
}

# Which potential supplies (donor orbital, vacancy orbital).
ORBITAL_CHOICES = {
    "frozen":       ("reference", "reference"),  # no relaxation
    "relaxed":      ("initial", "final"),        # each orbital from the state that occupies it
    "initial-hole": ("initial", "initial"),      # common potential with hole in v
    "final-hole":   ("final", "final"),          # common potential with hole in d
}
ENERGY_CHOICES = ("auto", "eigenvalue", "delta-scf")


def _progress(message: str):
    print(f"[atomic-dhfs] {message}", flush=True)


class Atom:
    """Runs and caches SCF calculations for one element."""

    def __init__(self, z: int, radial_dir=DEFAULT_RADIAL_DIR, workdir="work",
                 alpha=1.5, rmax=75.0, nr=1200, quiet=False):
        if not 1 <= int(z) <= 118:
            raise ValueError("Atomic number must be between 1 and 118.")
        el = element(int(z))
        self.z, self.symbol, self.name = int(z), el.symbol, el.name
        self.mass = float(el.atomic_weight)
        self.alpha, self.rmax, self.nr, self.quiet = alpha, rmax, nr, quiet
        self.work = Path(workdir).resolve()
        self.radial_dir = Path(radial_dir).resolve()
        self._exe = None
        self._cache: dict = {}
        self._run_dir = None
        self._reference = None
        self._transitions: dict = {}     # (vacancy, donor) -> None, for the file index
        self._selected: list = []        # --orbitals choices evaluated in this run folder

    @property
    def run_dir(self) -> Path:
        """work/wavefunctions/<symbol>/<yymmdd_hhmmss>, created on first use and never reused.

        Local time. A second run within the same second gets the suffix _2, _3...
        """
        if self._run_dir is None:
            parent = self.work / "wavefunctions" / self.symbol
            parent.mkdir(parents=True, exist_ok=True)
            stamp = datetime.now().strftime("%y%m%d_%H%M%S")
            candidate, number = parent / stamp, 1
            while True:
                try:
                    candidate.mkdir()
                    break
                except FileExistsError:
                    number += 1
                    candidate = parent / f"{stamp}_{number}"
            self._run_dir = candidate
        return self._run_dir

    def use_reference(self, reference: dict):
        """Start a new run folder if a reused Atom gets a different configuration."""
        signature = tuple(sorted(reference.items()))
        if self._reference not in (None, signature):
            self._run_dir = None
            self._cache.clear()
            self._transitions.clear()
            self._selected.clear()
        self._reference = signature

    def log(self, message):
        if not self.quiet:
            _progress(message)

    def scf(self, config: dict, name: str) -> dhfs.SCFResult:
        """Self-consistent calculation of ``config``; results in <run_dir>/states/name."""
        signature = tuple(sorted(config.items()))
        if signature not in self._cache:
            if self._exe is None:
                self.log("Compiling RADIAL DHFS Fortran program...")
                self._exe = dhfs.compile_dhfs(self.radial_dir, self.work / "build")
            self.log(f"SCF for {name}: {cfg.electron_count(config):g} electrons, grid={self.nr}")
            self._cache[signature] = dhfs.run_dhfs(
                self._exe, self.z, self.symbol, self.name, self.mass, config,
                self.run_dir / "states" / name, self.alpha, self.rmax, self.nr)
            state_dir = self.run_dir / "states" / name
            export_state(self._cache[signature], self.symbol, state_dir)

            # The CSV/JSON exports now contain everything used downstream.
            # Remove the raw Fortran input/output and the temporary build
            # (including the executable and copied Fortran sources).
            dhfs.cleanup_dhfs_files(state_dir)
            build_dir = self.work / "build"
            if build_dir.exists():
                import shutil
                shutil.rmtree(build_dir)
            self._exe = None
        return self._cache[signature]


def _state_name(key) -> str:
    n, l, two_j = key
    return f"hole_{n}{cfg.LETTERS[l]}{two_j}_2"


def export_wavefunctions(orbitals: dict, symbol: str, output_dir: Path) -> dict:
    """One CSV per bound orbital (r, P, Q) plus a manifest."""
    output_dir.mkdir(parents=True, exist_ok=True)
    manifest = {
        "element": symbol,
        "radial_coordinate": "r in Bohr radii (a0)",
        "components": {"P": "large radial Dirac component", "Q": "small radial Dirac component"},
        "component_units": "a0^(-1/2)",
        "normalization": "integral_0^infinity (P^2 + Q^2) dr = 1",
        "energy_unit": "Hartree (Eh)",
        "files": [],
    }
    for key in sorted(orbitals):
        orb = orbitals[key]
        filename = f"{symbol}_{orb.n}{cfg.LETTERS[orb.l]}{orb.two_j}_2.csv"
        np.savetxt(output_dir / filename, np.column_stack((orb.r, orb.p, orb.q)),
                   delimiter=",", header="r_a0,P_large_a0^(-1/2),Q_small_a0^(-1/2)",
                   comments="", fmt="%.12e")
        manifest["files"].append({
            "file": filename, "orbital": orb.label, "n": orb.n, "l": orb.l,
            "two_j": orb.two_j, "occupation": orb.occupation,
            "eigenvalue_Eh": orb.energy_eh, "radial_points": int(len(orb.r)),
            "radial_norm_integral": orb.norm, "nodes": orb.nodes,
        })
    (output_dir / "manifest.json").write_text(json.dumps(manifest, indent=2))
    return manifest


def export_state(scf: dhfs.SCFResult, symbol: str, directory: Path):
    """Wavefunctions, potential and a summary of one SCF state."""
    export_wavefunctions(scf.orbitals, symbol, directory / "wavefunctions")
    rows = [[dhfs._fortran_float(v) for v in line.split()]
            for line in (directory / "potden.dat").read_text().splitlines()
            if line.strip() and not line.lstrip().startswith("#")]
    np.savetxt(directory / "potential.csv", np.asarray(rows), delimiter=",", comments="",
               header="r_a0,rV_total,rV_nuclear,rV_electronic,rV_exchange,rho", fmt="%.7e")
    (directory / "state.json").write_text(json.dumps({
        "Z": scf.z,
        "electrons": cfg.electron_count(scf.config),
        "charge": scf.z - cfg.electron_count(scf.config),
        "configuration": cfg.as_dict(scf.config),
        "total_energy_Eh": scf.total_energy_eh,
        "eigenvalues_Eh": {o.label: o.energy_eh for o in scf.orbitals.values()},
    }, indent=2))


def write_run_manifest(atom: Atom, reference_scf: dhfs.SCFResult):
    """manifest.json of the run folder: the reference orbitals, stored under states/."""
    source = reference_scf.directory / "wavefunctions"
    manifest = json.loads((source / "manifest.json").read_text())
    for entry in manifest["files"]:
        entry["file"] = (source / entry["file"]).relative_to(atom.run_dir).as_posix()
    (atom.run_dir / "manifest.json").write_text(json.dumps(manifest, indent=2))


def write_orbital_index(atom: Atom, reference: dict):
    """orbital_files.json: the CSV pair belonging to each line and --orbitals choice."""
    def orbital_file(config, key):
        scf = atom._cache.get(tuple(sorted(config.items())))
        if scf is None:
            return None
        n, l, two_j = key
        name = f"{atom.symbol}_{n}{cfg.LETTERS[l]}{two_j}_2.csv"
        return (scf.directory / "wavefunctions" / name).relative_to(atom.run_dir).as_posix()

    transitions = []
    for vacancy_key, donor_key in sorted(atom._transitions):
        states = {"reference": reference,
                  "initial": cfg.remove_electron(reference, vacancy_key)[0],
                  "final": cfg.remove_electron(reference, donor_key)[0]}
        setups = {}
        for orbitals, (donor_source, vacancy_source) in ORBITAL_CHOICES.items():
            donor = orbital_file(states[donor_source], donor_key)
            vacancy = orbital_file(states[vacancy_source], vacancy_key)
            if donor and vacancy:
                setups[orbitals] = {"available": True, "donor_file": donor,
                                    "vacancy_file": vacancy}
            else:
                setups[orbitals] = {"available": False,
                                    "reason": "hole state not calculated in this run; "
                                              "use --compare to calculate all of them"}
        transitions.append({"from": cfg.label(donor_key), "to": cfg.label(vacancy_key),
                            "setups": setups})
    (atom.run_dir / "orbital_files.json").write_text(json.dumps({
        "description": "Orbital files to use for each transition and --orbitals choice",
        "paths_relative_to": "the folder containing this file",
        "donor": "upper orbital (the electron before emission)",
        "vacancy": "lower orbital (the hole that is filled)",
        "orbitals_used_in_this_run": atom._selected,
        "transitions": transitions,
    }, indent=2))


def e1_rate_per_electron(omega, angular, radial, two_j_donor) -> float:
    """Einstein A (s^-1) of one donor electron into a completely empty subshell."""
    strength = (angular * radial) ** 2
    return (4.0 / 3.0) * ALPHA_FS**3 * omega**3 * strength / (two_j_donor + 1) / ATOMIC_TIME_S


def _spectator_overlap(initial, final, occupations, active) -> float:
    """Product of same-subshell overlaps^2 over the electrons that do not jump.

    Diagonal approximation to the many-electron overlap; diagnostic only.
    """
    log_product = 0.0
    for key, occ in occupations.items():
        spectators = occ - active.count(key)
        if spectators > 0 and key in initial.orbitals and key in final.orbitals:
            s = abs(me.overlap(initial.orbitals[key], final.orbitals[key]))
            log_product += 2.0 * spectators * np.log(min(s, 1.0))
    return float(np.exp(log_product))


def transition_lines(atom: Atom, reference: dict, vacancy_key, orbitals="frozen",
                     energy="auto", operator="retarded-length", energy_source="calculated"):
    """All E1 lines filling ``vacancy_key``. Returns (lines, notes)."""
    if orbitals not in ORBITAL_CHOICES:
        raise ValueError(f"orbitals must be one of {tuple(ORBITAL_CHOICES)}")
    if energy not in ENERGY_CHOICES:
        raise ValueError(f"energy must be one of {ENERGY_CHOICES}")
    if operator not in me.OPERATORS:
        raise ValueError(f"operator must be one of {me.OPERATORS}")
    if energy_source not in line_energies.SOURCES:
        raise ValueError(f"energy_source must be one of {line_energies.SOURCES}")
    if energy == "auto":
        energy = "eigenvalue" if orbitals == "frozen" else "delta-scf"
    if reference.get(vacancy_key, 0.0) <= 0:
        raise ValueError(f"{cfg.label(vacancy_key)} has no electron in the reference "
                         "configuration, so a hole cannot be created.")

    ref = atom.scf(reference, "reference")
    initial_config, note = cfg.remove_electron(reference, vacancy_key)
    notes = [note] if note else []
    need_initial = energy == "delta-scf" or "initial" in ORBITAL_CHOICES[orbitals]
    need_final = energy == "delta-scf" or "final" in ORBITAL_CHOICES[orbitals]
    initial = atom.scf(initial_config, _state_name(vacancy_key)) if need_initial else None

    nv, lv, two_jv = vacancy_key
    ref_vacancy = ref.orbitals[vacancy_key]
    lines = []
    for donor_key in sorted(reference):
        nd, ld, two_jd = donor_key
        q_donor = initial_config.get(donor_key, 0.0)
        # E1: opposite parity and |j_d - j_v| <= 1; donor must lie above the vacancy.
        if (ld + lv) % 2 == 0 or abs(two_jd - two_jv) > 2 or q_donor <= 0:
            continue
        if ref.orbitals[donor_key].energy_eh <= ref_vacancy.energy_eh:
            continue
        try:
            final_config, note = cfg.remove_electron(reference, donor_key)
        except ValueError as exc:
            notes.append(f"{cfg.label(donor_key)} skipped: {exc}")
            continue
        if note:
            notes.append(note)
        final = atom.scf(final_config, _state_name(donor_key)) if need_final else None

        states = {"reference": ref, "initial": initial, "final": final}
        donor_source, vacancy_source = ORBITAL_CHOICES[orbitals]
        donor = states[donor_source].orbitals[donor_key]
        vac = states[vacancy_source].orbitals[vacancy_key]
        if energy == "eigenvalue":
            omega = ref.orbitals[donor_key].energy_eh - ref_vacancy.energy_eh
        else:
            omega = initial.total_energy_eh - final.total_energy_eh
        if omega <= 0:
            notes.append(f"{donor.label} skipped: non-positive photon energy ({omega:g} Eh)")
            continue

        angular = me.reduced_c1(vac.j, donor.j)
        holes = two_jv + 1 - initial_config[vacancy_key]
        per_vacancy = q_donor * holes / (two_jv + 1)

        def evaluate(w):
            """Radial integrals and per-electron rates at photon energy w (Eh)."""
            radial = {op: me.radial_integral(vac, donor, w, op) for op in me.OPERATORS}
            rate = {op: e1_rate_per_electron(w, angular, radial[op], two_jd)
                    for op in me.OPERATORS}
            return radial, rate

        omega_calc = omega
        radial, a_electron = evaluate(omega_calc)
        a_calc = a_electron[operator] * per_vacancy
        used_source, table_line = "calculated", None
        if energy_source != "calculated":
            found = line_energies.lookup(energy_source, atom.z, vacancy_key, donor_key)
            if found is None:
                notes.append(f"{donor.label} -> {vac.label}: not in {energy_source}; "
                             "calculated energy used.")
            else:
                omega, table_line = found[0] / HARTREE_EV, found[1]
                used_source = energy_source
                radial, a_electron = evaluate(omega)
                if abs(omega / omega_calc - 1) > 0.10:
                    notes.append(f"{donor.label} -> {vac.label}: {energy_source} energy differs "
                                 "from the calculated one by more than 10 %.")
        reduced = angular * radial[operator]
        line = {
            "from": donor.label, "to": vac.label,
            "donor_occupation": q_donor,
            "photon_energy_eV": omega * HARTREE_EV,
            "energy_source": used_source,
            "table_line": table_line,
            "photon_energy_calculated_eV": omega_calc * HARTREE_EV,
            "einstein_A_vacancy_at_calculated_energy_s-1": a_calc,
            "radial_integral_au": radial[operator],
            "angular_reduced_C1": angular,
            "line_strength_au": reduced**2,
            "oscillator_strength_absorption": (2.0 / 3.0) * omega * reduced**2 / (two_jv + 1),
            "einstein_A_s-1": a_electron[operator],
            "einstein_A_vacancy_s-1": a_electron[operator] * per_vacancy,
            "einstein_A_vacancy_by_operator_s-1":
                {op: a_electron[op] * per_vacancy for op in me.OPERATORS},
        }
        if orbitals == "relaxed":
            line["spectator_overlap_factor"] = _spectator_overlap(
                initial, final, initial_config, [donor_key, vacancy_key])
        lines.append(line)
    lines.sort(key=lambda x: x["photon_energy_eV"])
    if not lines:
        notes.append(f"No occupied subshell can fill {cfg.label(vacancy_key)} by an E1 transition.")
    return lines, sorted(set(notes))


def calculate(z: int, vacancy: str, radial_dir=DEFAULT_RADIAL_DIR, workdir="work",
              alpha=1.5, rmax=75.0, nr=1200, *, charge=0, config=None,
              occupation_mode="average", overrides=None, orbitals="frozen",
              energy="auto", operator="retarded-length", energy_source="calculated",
              atom: Atom | None = None, quiet=False):
    vacancy = vacancy.upper().strip()
    if vacancy not in VACANCIES:
        raise ValueError(f"Vacancy must be one of {', '.join(VACANCIES)}")
    if energy_source != "calculated" and (charge or config is not None or overrides):
        raise ValueError("Tabulated line energies apply to neutral ground-state atoms only; "
                         "drop --charge/--config/--occ or use calculated energies.")
    atom = atom or Atom(z, radial_dir, workdir, alpha, rmax, nr, quiet)
    reference = cfg.build_configuration(atom.z, charge, config, occupation_mode, overrides)
    key = VACANCIES[vacancy]
    atom.use_reference(reference)
    lines, notes = transition_lines(atom, reference, key, orbitals, energy, operator,
                                    energy_source)
    ref = atom.scf(reference, "reference")
    write_run_manifest(atom, ref)
    atom._transitions.update({(key, cfg.parse_label(t["from"])): None for t in lines})
    if orbitals not in atom._selected:
        atom._selected.append(orbitals)
    write_orbital_index(atom, reference)
    total = sum(t["einstein_A_vacancy_s-1"] for t in lines)
    used_energy = energy if energy != "auto" else (
        "eigenvalue" if orbitals == "frozen" else "delta-scf")
    return {
        "element": atom.name, "symbol": atom.symbol, "Z": atom.z,
        "vacancy": vacancy, "vacancy_orbital": cfg.label(key),
        "model": f"DHFS, alpha={atom.alpha:g}; orbitals={orbitals}; energy={used_energy}; "
                 f"E1 operator={operator}; photon energies={energy_source}",
        "settings": {"charge": atom.z - cfg.electron_count(reference), "orbitals": orbitals,
                     "energy": used_energy, "operator": operator, "alpha": atom.alpha,
                     "grid": atom.nr, "rmax": atom.rmax,
                     "occupation_mode": occupation_mode, "energy_source": energy_source},
        "reference_configuration": cfg.as_dict(reference),
        "notes": notes,
        "transitions": lines,
        "total_E1_rate_per_vacancy_s-1": total,
        "total_E1_width_eV": total * HBAR_EV_S,
        "wavefunction_directory": str(ref.directory / "wavefunctions"),
        "wavefunction_manifest": str(atom.run_dir / "manifest.json"),
        "number_of_exported_orbitals": len(ref.orbitals),
        "workdir": str(atom.work),
        "run_directory": str(atom.run_dir),
        "orbital_file_index": str(atom.run_dir / "orbital_files.json"),
    }


def compare(z: int, vacancy: str, *, operator="retarded-length", **kwargs):
    """The same lines with neutral (frozen) and vacancy-relaxed orbitals."""
    quiet = kwargs.pop("quiet", False)
    atom = kwargs.pop("atom", None) or Atom(
        z, kwargs.pop("radial_dir", DEFAULT_RADIAL_DIR), kwargs.pop("workdir", "work"),
        kwargs.pop("alpha", 1.5), kwargs.pop("rmax", 75.0), kwargs.pop("nr", 1200), quiet)
    runs = {name: calculate(z, vacancy, atom=atom, orbitals=name, operator=operator, **kwargs)
            for name in ORBITAL_CHOICES}
    by_line = {name: {t["from"]: t for t in run["transitions"]} for name, run in runs.items()}
    rows = []
    for t in runs["frozen"]["transitions"]:
        if not all(t["from"] in by_line[name] for name in by_line):
            continue
        frozen, relaxed = by_line["frozen"][t["from"]], by_line["relaxed"][t["from"]]
        row = {
            "from": t["from"], "to": t["to"],
            "energy_frozen_eV": frozen["photon_energy_calculated_eV"],
            "energy_deltaSCF_eV": relaxed["photon_energy_calculated_eV"],
            "energy_shift_eV": (relaxed["photon_energy_calculated_eV"]
                                - frozen["photon_energy_calculated_eV"]),
            "rate_energy_source": frozen["energy_source"],
            "tabulated_energy_eV": (frozen["photon_energy_eV"]
                                    if frozen["energy_source"] != "calculated" else None),
        }
        for name in ORBITAL_CHOICES:
            tag = name.replace("-", "_")
            row[f"S_{tag}_au"] = by_line[name][t["from"]]["line_strength_au"]
            row[f"A_{tag}_s-1"] = by_line[name][t["from"]]["einstein_A_vacancy_s-1"]
        row["S_change_percent"] = 100 * (row["S_relaxed_au"] / row["S_frozen_au"] - 1)
        row["A_change_percent"] = 100 * (row["A_relaxed_s-1"] / row["A_frozen_s-1"] - 1)
        row["spectator_overlap_factor"] = relaxed["spectator_overlap_factor"]
        rows.append(row)
    return {
        "element": atom.name, "Z": atom.z, "vacancy": runs["frozen"]["vacancy"],
        "operator": operator,
        "definitions": {
            "frozen": "reference-configuration orbitals, eigenvalue-difference energy",
            "relaxed": "donor orbital from initial-hole SCF, vacancy orbital from final-hole "
                       "SCF, total-energy (delta-SCF) photon energy",
            "initial_hole / final_hole": "both orbitals from one hole-state SCF, delta-SCF energy",
        },
        "rows": rows,
        "models": runs,
    }


def write_comparison(result: dict, directory: Path):
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "comparison.json").write_text(json.dumps(result, indent=2))
    if result["rows"]:
        with open(directory / "comparison.csv", "w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(result["rows"][0]))
            writer.writeheader()
            writer.writerows(result["rows"])


def _option_error(vacancy, orbitals, energy, energy_source, compare_setups, scf_only):
    """Message for an invalid combination of options, or None."""
    if not scf_only and not vacancy:
        return "a vacancy is required unless --scf-only is given"
    if compare_setups and (orbitals != "frozen" or energy != "auto" or scf_only):
        return "--compare runs every orbital choice; drop --orbitals/--energy/--scf-only"
    if scf_only and energy_source != "calculated":
        return "--energy-source has no effect with --scf-only"
    return None


def _atomic_number(target) -> int:
    """Atomic number from 79, "79" or "Au"."""
    try:
        return int(target)
    except ValueError:
        try:
            return int(element(target).atomic_number)
        except ValueError:
            raise ValueError(f"unknown element {target!r}") from None


def _print_scf(atom: Atom, reference: dict, scf: dhfs.SCFResult):
    print(f"{atom.name}, Z={atom.z}, charge {atom.z - cfg.electron_count(reference):+g}")
    print(f"Total energy: {scf.total_energy_eh:.6f} Eh")
    print(f"{'Subshell':10s} {'q':>7s} {'E (Eh)':>16s} {'E (eV)':>16s}")
    for orb in sorted(scf.orbitals.values(), key=lambda o: o.energy_eh):
        print(f"{orb.label:10s} {orb.occupation:7.3f} {orb.energy_eh:16.6f} "
              f"{orb.energy_eh * HARTREE_EV:16.3f}")
    print(f"Potential and orbitals: {atom.run_dir / 'states' / 'reference'}")
    print(f"Wavefunctions: {scf.directory / 'wavefunctions'}")


def _print_comparison(atom: Atom, result: dict, operator: str, energy_source: str):
    print(f"\n{atom.name}: filling {result['vacancy']}; operator={operator}")
    print(f"{'Line':16s} {'E frozen':>11s} {'E dSCF':>11s} {'A frozen':>11s} "
          f"{'A relaxed':>11s} {'dA %':>7s} {'dS %':>7s}")
    for r in result["rows"]:
        print(f"{r['from'] + '->' + r['to']:16s} {r['energy_frozen_eV']:11.2f} "
              f"{r['energy_deltaSCF_eV']:11.2f} {r['A_frozen_s-1']:11.4e} "
              f"{r['A_relaxed_s-1']:11.4e} {r['A_change_percent']:7.2f} "
              f"{r['S_change_percent']:7.2f}")
    for note in result["models"]["frozen"]["notes"]:
        print(f"Note: {note}")
    if energy_source != "calculated":
        print(f"Rates use {energy_source} line energies where listed; "
              "the E columns are still the calculated ones.")
    print(f"Energies in eV, A per vacancy in s^-1.\nSaved: {atom.run_dir / 'comparison.csv'}")


def _print_result(atom: Atom, result: dict):
    print(f"{result['element']} ({result['symbol']}), Z={atom.z}; vacancy {result['vacancy']}")
    print(result["model"])
    for note in result["notes"]:
        print(f"Note: {note}")
    print(f"{'Transition':16s} {'Energy (eV)':>13s} {'A/electron':>13s} "
          f"{'A/vacancy':>13s} {'S (a.u.)':>13s}  Energy source")
    for t in result["transitions"]:
        print(f"{t['from'] + ' -> ' + t['to']:16s} {t['photon_energy_eV']:13.4f} "
              f"{t['einstein_A_s-1']:13.5e} {t['einstein_A_vacancy_s-1']:13.5e} "
              f"{t['line_strength_au']:13.5e}  {t['energy_source']}")
    print(f"Total E1 width: {result['total_E1_width_eV']:.5g} eV (rates in s^-1)")
    print(f"Full results: {atom.run_dir / 'transitions.json'}")


def run(target, vacancy=None, *, charge=0, config=None, occupation_mode="average",
        occ=None, orbitals="frozen", energy="auto", operator="retarded-length",
        energy_source="calculated", compare_setups=False, scf_only=False,
        radial_dir=DEFAULT_RADIAL_DIR, workdir="work", alpha=1.5, grid=1200,
        rmax=75.0, verbose=True) -> dict:
    """One complete calculation, including the output files.

    ``target`` is an element symbol or atomic number. Every call uses a new run
    folder. Returns the result dictionary; its "run_directory" entry is that
    folder. Raises ValueError or RuntimeError on failure.
    """
    message = _option_error(vacancy, orbitals, energy, energy_source,
                            compare_setups, scf_only)
    if message:
        raise ValueError(message)
    z = _atomic_number(target)
    atom = Atom(z, radial_dir, Path(workdir), alpha, rmax, grid, quiet=not verbose)

    if scf_only:
        reference = cfg.build_configuration(z, charge=charge, config=config,
                                            mode=occupation_mode, overrides=occ)
        scf = atom.scf(reference, "reference")
        write_run_manifest(atom, scf)
        if verbose:
            _print_scf(atom, reference, scf)
        return {
            "Z": z, "symbol": atom.symbol,
            "total_energy_Eh": scf.total_energy_eh,
            "eigenvalues_Eh": {o.label: o.energy_eh for o in scf.orbitals.values()},
            "run_directory": str(atom.run_dir),
        }

    options = dict(charge=charge, config=config, occupation_mode=occupation_mode,
                   overrides=occ, operator=operator, energy_source=energy_source)

    if compare_setups:
        result = compare(z, vacancy, atom=atom, **options)
        write_comparison(result, atom.run_dir)
        (atom.run_dir / "transitions.json").write_text(
            json.dumps(result["models"]["frozen"], indent=2))
        if verbose:
            _print_comparison(atom, result, operator, energy_source)
        result["run_directory"] = str(atom.run_dir)
        return result

    result = calculate(z, vacancy, atom=atom, orbitals=orbitals, energy=energy, **options)
    (atom.run_dir / "transitions.json").write_text(json.dumps(result, indent=2))
    if verbose:
        _print_result(atom, result)
    return result


def main(argv=None):
    """Command-line wrapper around run()."""
    ap = argparse.ArgumentParser(description="DHFS potentials and bound-bound E1 transitions.")
    ap.add_argument("element", help="Element symbol or atomic number, e.g. Au or 79")
    ap.add_argument("vacancy", nargs="?", help="K, L1-L3, or M1-M5 (not needed with --scf-only)")
    ap.add_argument("--charge", type=int, default=0,
                    help="Positive ion charge of the reference configuration")
    ap.add_argument("--config", help="Custom reference configuration, e.g. '[Ar] 3d5 4s1' "
                                     "or '1s1/2=2 2s1/2=1'")
    ap.add_argument("--occupation-mode", choices=cfg.OCCUPATION_MODES, default="average",
                    help="How open nl shells are split into j subshells (default: average)")
    ap.add_argument("--occ", help="Explicit subshell occupations, e.g. '4f5/2=1 4f7/2=0'")
    ap.add_argument("--orbitals", choices=tuple(ORBITAL_CHOICES), default="frozen",
                    help="Orbitals in the transition integral (default: frozen)")
    ap.add_argument("--energy", choices=ENERGY_CHOICES, default="auto",
                    help="auto = eigenvalue for frozen, delta-SCF otherwise")
    ap.add_argument("--operator", choices=me.OPERATORS, default="retarded-length",
                    help="E1 operator; length = non-retarded form of the first version")
    ap.add_argument("--energy-source", choices=line_energies.SOURCES, default="calculated",
                    help="Photon energy used in the rates: calculated (default) or a "
                         "tabulated neutral-atom line energy")
    ap.add_argument("--compare", action="store_true",
                    help="Compare neutral/frozen with vacancy-relaxed orbitals")
    ap.add_argument("--scf-only", action="store_true",
                    help="Only compute the potential and orbitals of the reference configuration")
    ap.add_argument("--radial-dir", default=DEFAULT_RADIAL_DIR,
                    help="Directory containing RADIAL DHFS.f; radial.f is in its parent")
    ap.add_argument("--workdir", default="work")
    ap.add_argument("--alpha", type=float, default=1.5)
    ap.add_argument("--grid", type=int, default=1200)
    ap.add_argument("--rmax", type=float, default=75.0)
    args = vars(ap.parse_args(argv))
    target = args.pop("element")
    args["compare_setups"] = args.pop("compare")
    message = _option_error(args["vacancy"], args["orbitals"], args["energy"],
                            args["energy_source"], args["compare_setups"], args["scf_only"])
    if message:
        ap.error(message)
    try:
        run(target, **args)
    except (ValueError, RuntimeError) as exc:
        ap.exit(1, f"error: {exc}\n")


if __name__ == "__main__":
    main()
