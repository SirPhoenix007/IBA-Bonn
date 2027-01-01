#!/usr/bin/env python3
"""Validation of the DHFS driver. Writes VALIDATION.md and validation.json.

    python validation/validate.py [--workdir DIR]

Sections: analytic one-electron limits, orbital checks, grid convergence,
published transition data, neutral/ionized energies, model comparison,
occupation prescriptions. Pass limits are stated next to each check.
"""
from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import atomic_transitions as at            # noqa: E402
import configurations as cfg               # noqa: E402
import dhfs                                # noqa: E402
import matrix_elements as me               # noqa: E402

HC_EV_A = 12398.419843
REF = json.loads((HERE / "reference_data.json").read_text())
NOTES = HERE / "interpretation.md"
CHECKS: list = []
OUT: list = []


def check(name, value, limit):
    ok = bool(abs(value) <= limit)
    CHECKS.append({"check": name, "value": float(value), "limit": limit, "passed": ok})
    return "pass" if ok else "**FAIL**"


def table(header, rows):
    OUT.append("| " + " | ".join(header) + " |")
    OUT.append("|" + "---|" * len(header))
    OUT.extend("| " + " | ".join(str(c) for c in row) + " |" for row in rows)
    OUT.append("")


def dirac_point(z, n, kappa):
    c = 1.0 / me.ALPHA_FS
    za = z * me.ALPHA_FS
    gamma = np.sqrt(kappa**2 - za**2)
    return c * c * ((1 + (za / (n - abs(kappa) + gamma)) ** 2) ** -0.5 - 1)


def hydrogenic(work):
    OUT.append("## 1. One-electron limit (point nucleus)\n")
    exe = dhfs.compile_dhfs(at.DEFAULT_RADIAL_DIR, work / "build")
    keys = [(1, 0, 1), (2, 0, 1), (2, 1, 1), (2, 1, 3), (3, 0, 1), (3, 2, 5)]
    rows, rates = [], []
    for z in (1, 26, 79):
        config = {k: 0.0 for k in keys}
        config[(2, 1, 3)] = 1.0
        scf = dhfs.run_dhfs(exe, z, "XX", "One-electron", 0.0, config, work / f"h{z}")
        worst = max(abs(o.energy_eh / dirac_point(z, k[0], o.kappa) - 1)
                    for k, o in scf.orbitals.items())
        a, b = scf.orbitals[(1, 0, 1)], scf.orbitals[(2, 1, 3)]
        rows.append([z, f"{a.energy_eh:.6f}", f"{dirac_point(z, 1, -1):.6f}", f"{worst:.1e}",
                     check(f"hydrogenic eigenvalues Z={z}", worst, 1e-6)])
        omega = b.energy_eh - a.energy_eh
        value = {op: at.e1_rate_per_electron(
            omega, me.reduced_c1(0.5, 1.5), me.radial_integral(a, b, omega, op), 3)
            for op in me.OPERATORS}
        gauge = value["retarded-velocity"] / value["retarded-length"] - 1
        rates.append([z] + [f"{value[op]:.5e}" for op in me.OPERATORS]
                     + [f"{gauge:.1e}", check(f"gauge agreement H-like Z={z}", gauge, 1e-6)])
    OUT.append("Eigenvalues against the exact Dirac formula (1s, 2s, 2p, 3s, 3d5/2):\n")
    table(["Z", "E(1s) DHFS (Eh)", "E(1s) exact (Eh)", "worst rel. error", "< 1e-6"], rows)
    OUT.append("2p3/2 → 1s rate (s⁻¹) and gauge agreement:\n")
    table(["Z", "length (non-retarded)", "retarded length", "retarded velocity",
           "vel/len − 1", "< 1e-6"], rates)
    nuclear = 1 / (1 + 1 / 1836.15267)
    h = float(rates[0][2]) * nuclear
    ref = REF["hydrogen_2p_1s_A_s-1"]["value"]
    OUT.append(f"Hydrogen with the reduced-mass factor: {h:.4e} s⁻¹ (reference {ref:.4e}): "
               f"{check('H 2p-1s rate', h / ref - 1, 2e-4)}.\n")


def orbital_checks(work):
    OUT.append("## 2. Normalization, orthogonality, gauge invariance\n")
    rows = []
    for symbol, z in (("Ar", 18), ("Fe", 26), ("Au", 79)):
        atom = at.Atom(z, workdir=work / symbol, quiet=True)
        ref = atom.scf(cfg.build_configuration(z), "reference")
        norm = max(abs(o.norm - 1) for o in ref.orbitals.values())
        orth = max(abs(me.overlap(a, b)) for a, b in
                   itertools.combinations(ref.orbitals.values(), 2) if a.kappa == b.kappa)
        res = at.calculate(z, "K", atom=atom)
        gauge = max(abs(t["einstein_A_vacancy_by_operator_s-1"]["retarded-velocity"]
                        / t["einstein_A_vacancy_by_operator_s-1"]["retarded-length"] - 1)
                    for t in res["transitions"])
        rows.append([symbol, len(ref.orbitals),
                     f"{norm:.1e} {check(symbol + ' norm', norm, 1e-5)}",
                     f"{orth:.1e} {check(symbol + ' orthogonality', orth, 1e-5)}",
                     f"{gauge:.1e} {check(symbol + ' frozen gauge', gauge, 1e-4)}"])
    OUT.append("Node counts (n − l − 1) are enforced for every orbital at run time.\n")
    table(["Atom", "orbitals", "max |norm−1| (<1e-5)", "max same-κ overlap (<1e-5)",
           "max gauge diff., K lines, frozen (<1e-4)"], rows)


def convergence(work):
    OUT.append("## 3. Grid convergence (K–L3, relaxed orbitals, ΔSCF energy)\n")
    for symbol, z in (("Fe", 26), ("Au", 79)):
        data = {}
        for nr, rmax in ((600, 75), (1200, 75), (2400, 75), (4800, 75), (2400, 150)):
            atom = at.Atom(z, workdir=work / f"{symbol}_{nr}_{rmax}", nr=nr, rmax=rmax, quiet=True)
            reference = cfg.build_configuration(z)
            res = at.calculate(z, "K", atom=atom, orbitals="relaxed")
            line = next(t for t in res["transitions"] if t["from"] == "2p3/2")
            ref = atom.scf(reference, "reference")
            data[(nr, rmax)] = (ref.orbitals[(1, 0, 1)].energy_eh,
                                ref.orbitals[(2, 1, 3)].energy_eh,
                                line["photon_energy_eV"], line["einstein_A_vacancy_s-1"])
        fine = data[(4800, 75)]
        rows = [[f"{nr}", rmax, f"{v[0]:.6f}", f"{v[1]:.6f}", f"{v[2]:.3f}", f"{v[3]:.6e}"]
                for (nr, rmax), v in data.items()]
        OUT.append(f"**{symbol}**\n")
        table(["points", "rmax", "E(1s) Eh", "E(2p3/2) Eh", "Kα1 ΔSCF eV", "A s⁻¹"], rows)
        d = data[(1200, 75)]
        results = [
            f"eigenvalues {check(symbol + ' grid eigenvalues', max(abs(d[i] / fine[i] - 1) for i in (0, 1)), 1e-5)}",
            f"energy {check(symbol + ' grid dSCF energy (eV)', d[2] - fine[2], 0.2)}",
            f"rate {check(symbol + ' grid rate', d[3] / fine[3] - 1, 1e-4)}",
            f"rmax {check(symbol + ' rmax rate', data[(2400, 150)][3] / data[(2400, 75)][3] - 1, 1e-4)}",
        ]
        OUT.append("Default grid (1200) against 4800 points (limits: eigenvalues 1e-5 rel., "
                   "energy 0.2 eV, rate 1e-4 rel.): " + ", ".join(results) + ".\n")


def published(work):
    OUT.append("## 4. Published K-shell data\n")
    OUT.append(f"Rates: {REF['k_shell']['rate_source']}.  \n"
               f"Energies: {REF['k_shell']['energy_source']}.\n")
    donors = {"KL2": "2p1/2", "KL3": "2p3/2", "KM2": "3p1/2", "KM3": "3p3/2"}
    e_rows, a_rows = [], []
    for z_text, entry in REF["k_shell"]["elements"].items():
        z = int(z_text)
        atom = at.Atom(z, workdir=work / f"pub{z}", quiet=True)
        runs = {name: at.calculate(z, "K", atom=atom, orbitals=name)
                for name in ("frozen", "relaxed")}
        old = at.calculate(z, "K", atom=atom, operator="length")
        by = {n: {t["from"]: t for t in r["transitions"]} for n, r in runs.items()}
        old_by = {t["from"]: t for t in old["transitions"]}
        for line, donor in donors.items():
            # M-shell lines of the lightest atoms involve the valence shell.
            exp = entry["line_energy_eV"][line]
            f, r = by["frozen"][donor], by["relaxed"][donor]
            e_rows.append([atom.symbol, line, f"{exp:.1f}",
                           f"{f['photon_energy_eV'] - exp:+.1f}",
                           f"{r['photon_energy_eV'] - exp:+.1f}"])
            pub = entry["total_width_eV"] * entry["fraction"][line] / at.HBAR_EV_S
            dev = [t["einstein_A_vacancy_s-1"] / pub - 1 for t in (old_by[donor], f, r)]
            # Same matrix elements with the tabulated photon energy (A scales as omega^3).
            at_exp = [t["einstein_A_vacancy_s-1"] * (exp / t["photon_energy_eV"]) ** 3 / pub - 1
                      for t in (f, r)]
            a_rows.append([atom.symbol, line, f"{pub:.3e}"]
                          + [f"{100 * d:+.1f}" for d in dev + at_exp])
            if z >= 26 and line in ("KL2", "KL3"):
                check(f"{atom.symbol} {line} frozen rate vs Scofield", dev[1], 0.03)
                check(f"{atom.symbol} {line} relaxed rate vs Scofield", dev[2], 0.03)
                check(f"{atom.symbol} {line} relaxed energy vs tabulated (rel.)",
                      r["photon_energy_eV"] / exp - 1, 0.01)
    OUT.append("Photon energy, calculated minus tabulated (eV). Frozen uses eigenvalue "
               "differences; relaxed uses ΔSCF. Breit and QED are in neither.\n")
    table(["Atom", "Line", "tabulated eV", "frozen", "relaxed ΔSCF"], e_rows)
    OUT.append("Rate per K vacancy, deviation from Scofield (%). The first column is the "
               "non-retarded operator of the original code (frozen orbitals), here with the "
               "occupancy factor added so it is comparable.\n")
    table(["Atom", "Line", "Scofield s⁻¹", "frozen, non-retarded", "frozen, retarded",
           "relaxed, retarded", "frozen at tabulated E", "relaxed at tabulated E"], a_rows)
    OUT.append("The last two columns replace the calculated photon energy by the tabulated one "
               "(ω³ rescaling), which separates energy error from matrix-element error. "
               "They are diagnostics, not model results.\n")
    OUT.append("Limits applied to Kα lines for Z ≥ 26: rates within 3 %, relaxed energies "
               "within 1 %. The other rows are reported without a limit.\n")


def energies(work):
    OUT.append("## 5. Neutral, ionized and excited configurations (ΔSCF)\n")
    rows = []
    for symbol, z in (("Li", 3), ("Ne", 10), ("Na", 11), ("Ar", 18)):
        atom = at.Atom(z, workdir=work / f"ip{z}", quiet=True)
        neutral = atom.scf(cfg.build_configuration(z), "reference")
        ion = atom.scf(cfg.build_configuration(z, charge=1), "ion")
        ip = (ion.total_energy_eh - neutral.total_energy_eh) * at.HARTREE_EV
        exp = REF["ionization_energy_eV"]["values"][symbol]
        rows.append([symbol, f"{ip:.3f}", f"{exp:.3f}", f"{100 * (ip / exp - 1):+.1f}",
                     check(f"{symbol} first ionization energy (rel.)", ip / exp - 1, 0.10)])
    OUT.append("First ionization energies:\n")
    table(["Atom", "ΔSCF eV", "reference eV", "diff %", "< 10 %"], rows)

    atom = at.Atom(11, workdir=work / "na", quiet=True)
    core = "1s1/2=2 2s1/2=2 2p1/2=2 2p3/2=4 "
    ground = atom.scf(cfg.build_configuration(11, config=core + "3s1/2=1 3p1/2=0 3p3/2=0"), "g")
    rows = []
    for upper, two_j in (("3p1/2", 1), ("3p3/2", 3)):
        other = "3p3/2" if upper == "3p1/2" else "3p1/2"
        excited = atom.scf(cfg.build_configuration(
            11, config=core + f"3s1/2=0 {upper}=1 {other}=0"), "x" + upper[-3])
        omega = excited.total_energy_eh - ground.total_energy_eh
        a, b = ground.orbitals[(3, 0, 1)], excited.orbitals[(3, 1, two_j)]
        rate = at.e1_rate_per_electron(omega, me.reduced_c1(0.5, two_j / 2),
                                       me.radial_integral(a, b, omega, "retarded-length"), two_j)
        ref = REF["sodium_D"]["lines"][upper]
        exp = HC_EV_A / ref["wavelength_A"]
        rescaled = rate * (exp / (omega * at.HARTREE_EV)) ** 3
        rows.append([upper + " → 3s", f"{omega * at.HARTREE_EV:.4f}", f"{exp:.4f}",
                     f"{rate:.3e}", f"{ref['A_s-1']:.3e}", f"{100 * (rate / ref['A_s-1'] - 1):+.1f}",
                     check(f"Na D {upper} rate", rate / ref["A_s-1"] - 1, 0.10),
                     f"{100 * (rescaled / ref['A_s-1'] - 1):+.1f}"])
    OUT.append(f"Sodium D lines, separate SCF for each state. {REF['sodium_D']['source']}. "
               "The NIST vacuum/air wavelength difference (0.03 %) is ignored here.\n")
    table(["Line", "ΔSCF eV", "observed eV", "A calc.", "A NIST", "diff %", "< 10 %",
           "diff % at observed E"], rows)


def models(work):
    OUT.append("## 6. Neutral vs vacancy-relaxed orbitals\n")
    for symbol, z in (("Fe", 26), ("Au", 79)):
        atom = at.Atom(z, workdir=work / f"cmp{z}", quiet=True)
        result = at.compare(z, "K", atom=atom)
        rows = [[f"{r['from']} → {r['to']}", f"{r['energy_shift_eV']:+.1f}",
                 f"{r['A_frozen_s-1']:.4e}", f"{r['A_relaxed_s-1']:.4e}",
                 f"{r['A_change_percent']:+.2f}", f"{r['S_change_percent']:+.2f}",
                 f"{100 * (r['A_initial_hole_s-1'] / r['A_frozen_s-1'] - 1):+.2f}",
                 f"{100 * (r['A_final_hole_s-1'] / r['A_frozen_s-1'] - 1):+.2f}",
                 f"{r['spectator_overlap_factor']:.3f}"] for r in result["rows"]]
        OUT.append(f"**{symbol} K**\n")
        table(["Line", "ΔE eV", "A neutral", "A relaxed", "ΔA %", "ΔS %",
               "initial-hole ΔA %", "final-hole ΔA %", "spectator overlap²"], rows)
    OUT.append("*spectator overlap²* is a diagonal estimate of the factor that the "
               "non-relaxing electrons would contribute. It is **not** applied to any rate.\n")


def occupations(work):
    OUT.append("## 7. Occupation prescriptions for an open shell (Al, K–M)\n")
    rows = []
    for mode in cfg.OCCUPATION_MODES:
        atom = at.Atom(13, workdir=work / f"al_{mode}", quiet=True)
        res = at.calculate(13, "K", atom=atom, occupation_mode=mode)
        by = {t["from"]: t["einstein_A_vacancy_s-1"] for t in res["transitions"]}
        rows.append([mode] + [f"{by[d]:.3e}" if d in by else "absent" for d in ("3p1/2", "3p3/2")])
        if mode == "average":
            check("Al KM3/KM2 statistical ratio", by["3p3/2"] / by["3p1/2"] / 2 - 1, 0.02)
    table(["mode", "3p1/2 → 1s (s⁻¹)", "3p3/2 → 1s (s⁻¹)"], rows)
    OUT.append("Aluminium has one 3p electron. Filling low j first removes the 3p3/2 line "
               "altogether; the statistical average gives both with a ratio near 2:1.\n")


def interpretation():
    OUT.append(NOTES.read_text())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workdir", help="Keep calculation files here (default: temporary)")
    ap.add_argument("--outdir", default=HERE, type=Path)
    args = ap.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(args.workdir or tmp).resolve()
        for section in (hydrogenic, orbital_checks, convergence, published,
                        energies, models, occupations):
            print(f"[validate] {section.__name__}", flush=True)
            section(work)
        interpretation()
    failed = [c for c in CHECKS if not c["passed"]]
    head = ["# Validation report", "",
            f"{len(CHECKS) - len(failed)} of {len(CHECKS)} checks within limits. "
            "Regenerate with `python validation/validate.py`. The limits are working "
            "tolerances chosen for this model, not accuracy guarantees.", ""]
    args.outdir.mkdir(parents=True, exist_ok=True)
    (args.outdir / "VALIDATION.md").write_text("\n".join(head + OUT))
    (args.outdir / "validation.json").write_text(json.dumps(CHECKS, indent=1))
    print(f"[validate] {len(CHECKS) - len(failed)}/{len(CHECKS)} passed")
    for c in failed:
        print("  FAIL", c)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
