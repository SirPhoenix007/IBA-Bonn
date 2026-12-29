#!/usr/bin/env python3
"""Deviation from Scofield's K-shell rates for every combination of options.

    python validation/benchmark_options.py [--workdir DIR]   (several minutes)

Needs xraylib and xraydb. Prints mean and maximum |deviation| in percent for
K-alpha (KL2, KL3) and K-beta (KM2, KM3) over Ar, Fe, Cu, Ag, Au.
"""
import argparse
import itertools
import json
from pathlib import Path
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import atomic_transitions as at  # noqa: E402

REF = json.loads((HERE / "reference_data.json").read_text())["k_shell"]["elements"]
LINES = {"KL2": "2p1/2", "KL3": "2p3/2", "KM2": "3p1/2", "KM3": "3p3/2"}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--workdir")
    args = ap.parse_args()
    rows = {}
    with tempfile.TemporaryDirectory() as tmp:
        for z, alpha in itertools.product(REF, (1.5, 1.0)):
            atom = at.Atom(int(z), workdir=Path(args.workdir or tmp) / f"{z}_{alpha}",
                           alpha=alpha, quiet=True)
            for orbitals, energy, source in itertools.product(
                    at.ORBITAL_CHOICES, ("eigenvalue", "delta-scf"),
                    ("calculated", "xraylib", "xraydb")):
                if source != "calculated" and energy == "delta-scf":
                    continue          # the table replaces the energy anyway
                result = at.calculate(int(z), "K", atom=atom, orbitals=orbitals,
                                      energy=energy, energy_source=source)
                for line, donor in LINES.items():
                    t = next(t for t in result["transitions"] if t["from"] == donor)
                    pub = REF[z]["total_width_eV"] * REF[z]["fraction"][line] / at.HBAR_EV_S
                    for op, a in t["einstein_A_vacancy_by_operator_s-1"].items():
                        label = energy if source == "calculated" else source
                        key = (alpha, orbitals, label, op)
                        rows.setdefault(key, {}).setdefault(line[:2], []).append(
                            abs(a / pub - 1) * 100)
            print(f"# done Z={z} alpha={alpha}", file=sys.stderr, flush=True)
    print("alpha orbitals      energy      operator            Ka mean  max   Kb mean  max")
    for key, v in sorted(rows.items(), key=lambda kv: (-kv[0][0], np.mean(kv[1]["KL"]))):
        print(f"{key[0]:<5} {key[1]:13s} {key[2]:11s} {key[3]:18s}"
              f" {np.mean(v['KL']):7.1f} {max(v['KL']):5.1f}"
              f" {np.mean(v['KM']):8.1f} {max(v['KM']):5.1f}")


if __name__ == "__main__":
    main()
