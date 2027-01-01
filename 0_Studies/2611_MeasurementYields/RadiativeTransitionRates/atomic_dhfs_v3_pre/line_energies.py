"""Tabulated X-ray line energies for neutral atoms, from xraylib or xraydb.

Both libraries are optional. Their values are evaluated reference tables, not
necessarily direct measurements, and the two can differ by a few eV.
"""
from __future__ import annotations

SOURCES = ("calculated", "xraylib", "xraydb")


def level_name(n: int, l: int, two_j: int) -> str:
    """(2, 1, 3) -> 'L3'; (1, 0, 1) -> 'K'."""
    shell = "KLMNOPQ"[n - 1]
    if n == 1:
        return shell
    index = 1 if l == 0 else 2 * l + (1 if two_j > 2 * l else 0)
    return f"{shell}{index}"


def lookup(source: str, z: int, vacancy_key, donor_key):
    """Return (energy_eV, line_label) or None if the table has no such line."""
    vacancy, donor = level_name(*vacancy_key), level_name(*donor_key)
    if source == "xraylib":
        try:
            import xraylib
        except ImportError as exc:
            raise RuntimeError("--energy-source xraylib needs: pip install xraylib") from exc
        code = getattr(xraylib, f"{vacancy}{donor}_LINE", None)
        if code is None:
            return None
        try:
            energy = xraylib.LineEnergy(z, code) * 1000.0
        except ValueError:
            return None
        return (energy, f"{vacancy}{donor}") if energy > 0 else None
    if source == "xraydb":
        try:
            import xraydb
        except ImportError as exc:
            raise RuntimeError("--energy-source xraydb needs: pip install xraydb") from exc
        for name, line in xraydb.xray_lines(z).items():
            levels = line.final_level.split(",")          # e.g. 'M4,5'
            names = [levels[0]] + [levels[0][0] + s for s in levels[1:]]
            if line.initial_level == vacancy and donor in names and line.energy > 0:
                label = f"{vacancy}-{line.final_level} ({name})"
                if len(names) > 1:
                    label += ", blend"
                return float(line.energy), label
        return None
    raise ValueError(f"Energy source must be one of {SOURCES}")
