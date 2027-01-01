"""Electron configurations in relativistic (n, l, 2j) subshells.

A configuration is a dict ``{(n, l, two_j): occupation}``. The neutral ground
state always comes from ``mendeleev``; ions, custom configurations, explicit
jj occupations and hole states are derived here.
"""
from __future__ import annotations

import re

from mendeleev import element

LETTERS = "spdfghik"
OCCUPATION_MODES = ("average", "jj-lowest")
MAX_SUBSHELLS = 50          # MSH in DHFS.f
_TOL = 1e-8

_REL_TOKEN = re.compile(r"(\d+)\s*([spdfghik])\s*(\d+)\s*/\s*2\s*=\s*(\d+(?:\.\d*)?|\.\d+)")


def label(key) -> str:
    n, l, two_j = key
    return f"{n}{LETTERS[l]}{two_j}/2"


def capacity(key) -> int:
    return key[2] + 1


def parse_label(text: str):
    """'2p3/2' -> (2, 1, 3)."""
    m = re.fullmatch(r"\s*(\d+)\s*([spdfghik])\s*(\d+)\s*/\s*2\s*", text)
    if not m:
        raise ValueError(f"Not a relativistic subshell label: {text!r}")
    key = (int(m.group(1)), LETTERS.index(m.group(2)), int(m.group(3)))
    _check_key(key)
    return key


def _check_key(key):
    n, l, two_j = key
    if not (n >= 1 and 0 <= l < n and two_j in (2 * l - 1, 2 * l + 1) and two_j > 0):
        raise ValueError(f"Impossible subshell n={n}, l={l}, 2j={two_j}")


def _expand_noble_gas_notation(conf: str, _seen=None) -> str:
    """Expand [He], [Ne], ... recursively in a mendeleev-style configuration."""
    _seen = set() if _seen is None else _seen
    conf = str(conf).strip()
    match = re.match(r"^\[([A-Z][a-z]?)\]\s*(.*)$", conf)
    if not match:
        return conf
    symbol, remainder = match.groups()
    if symbol in _seen:
        raise ValueError(f"Recursive noble-gas core in configuration: {conf!r}")
    core = _expand_noble_gas_notation(str(element(symbol).econf), _seen | {symbol})
    return (core + " " + remainder).strip()


def parse_nonrelativistic(conf: str) -> dict:
    """'[Ar] 3d5 4s' -> {(n, l): occupation}. A bare '4s' means one electron."""
    expanded = _expand_noble_gas_notation(conf)
    pattern = r"(\d+)\s*([spdfghik])(\d+(?:\.\d+)?(?![spdfghik\d]))?"
    residue = re.sub(r"[.,\s]+", "", re.sub(pattern, "", expanded))
    if residue:
        raise ValueError(f"Unrecognized text in electron configuration: {residue!r}")
    entries: dict = {}
    for n_text, letter, occ_text in re.findall(pattern, expanded):
        n, l = int(n_text), LETTERS.index(letter)
        occ = float(occ_text) if occ_text else 1.0
        entries[(n, l)] = entries.get((n, l), 0.0) + occ
    for (n, l), occ in entries.items():
        if l >= n or occ > 4 * l + 2 + _TOL:
            raise ValueError(f"Invalid subshell {n}{LETTERS[l]}{occ:g}")
    return entries


def parse_relativistic(text: str) -> dict:
    """'2p1/2=1 2p3/2=2.5' -> {(2,1,1): 1.0, (2,1,3): 2.5}."""
    residue = re.sub(r"[,;\s]+", "", _REL_TOKEN.sub("", text))
    if residue:
        raise ValueError(f"Unrecognized text in relativistic occupations: {residue!r}")
    out: dict = {}
    for n, letter, two_j, occ in _REL_TOKEN.findall(text):
        key = (int(n), LETTERS.index(letter), int(two_j))
        _check_key(key)
        if key in out:
            raise ValueError(f"Subshell {label(key)} given twice")
        out[key] = float(occ)
    return out


def split_jj(entries: dict, mode: str = "average") -> dict:
    """Split non-relativistic (n,l) occupations into j = l -/+ 1/2.

    average    statistical: each j gets N * (2j+1) / (4l+2)
    jj-lowest  fill j = l-1/2 first (the behaviour of the first version)
    """
    if mode not in OCCUPATION_MODES:
        raise ValueError(f"Occupation mode must be one of {OCCUPATION_MODES}")
    out = {}
    for (n, l), total in sorted(entries.items()):
        if l == 0:
            out[(n, l, 1)] = total
            continue
        if mode == "average":
            low = total * (2 * l) / (4 * l + 2)
        else:
            low = min(total, 2.0 * l)
        for key, occ in (((n, l, 2 * l - 1), low), ((n, l, 2 * l + 1), total - low)):
            if occ > _TOL:
                out[key] = occ
    return out


def round_for_dhfs(config: dict) -> dict:
    """DHFS reads occupations with F6.3. Round while keeping each (n,l) total."""
    groups: dict = {}
    for key in sorted(config):
        groups.setdefault(key[:2], []).append(key)
    out = {}
    for keys in groups.values():
        remaining = round(sum(config[k] for k in keys), 3)
        for k in keys[:-1]:
            out[k] = round(config[k], 3)
            remaining = round(remaining - out[k], 3)
        out[keys[-1]] = remaining
    return out


def electron_count(config: dict) -> float:
    return float(sum(config.values()))


def validate(config: dict, z: int):
    if not config:
        raise ValueError("Empty electron configuration.")
    if len(config) > MAX_SUBSHELLS:
        raise ValueError(f"DHFS supports at most {MAX_SUBSHELLS} relativistic subshells.")
    for key, occ in config.items():
        _check_key(key)
        if not -_TOL <= occ <= capacity(key) + _TOL:
            raise ValueError(f"Occupation {occ:g} of {label(key)} is outside 0..{capacity(key)}")
    total = electron_count(config)
    if total < 1 - _TOL:
        raise ValueError("A configuration needs at least one electron.")
    if total > z + 1 + _TOL:
        raise ValueError(f"DHFS accepts at most Z+1 = {z + 1} electrons; got {total:g}.")


def build_configuration(z: int, charge: int = 0, config: str | None = None,
                        mode: str = "average", overrides: str | None = None) -> dict:
    """Reference configuration for element ``z``.

    charge     positive ion built with mendeleev's ionization order
    config     custom configuration replacing the mendeleev one, either
               '[Ar] 3d5 4s1' (split according to ``mode``) or explicit
               '1s1/2=2 2s1/2=1 ...'
    overrides  relativistic occupations that replace individual subshells
    """
    if config is not None:
        if charge:
            raise ValueError("Give either a charge or a custom configuration; "
                             "the electron count of a configuration fixes its charge.")
        if "/" in config:
            shells = parse_relativistic(config)
        else:
            shells = split_jj(parse_nonrelativistic(config), mode)
    else:
        el = element(z)
        neutral = parse_nonrelativistic(str(el.econf))
        if abs(sum(neutral.values()) - z) > _TOL:
            raise ValueError(f"mendeleev configuration of Z={z} does not hold {z} electrons")
        if charge < 0:
            raise ValueError("For an anion give the configuration explicitly (--config).")
        if charge >= z:
            raise ValueError(f"Charge {charge} leaves no electrons for Z={z}.")
        if charge:
            ion = el.ec.ionize(charge).conf
            neutral = {(n, LETTERS.index(s)): float(q) for (n, s), q in ion.items() if q}
        shells = split_jj(neutral, mode)
    if overrides:
        shells.update(parse_relativistic(overrides))
    shells = round_for_dhfs(shells)
    validate(shells, z)
    return shells


def remove_electron(config: dict, key):
    """Create a hole in subshell ``key``. Returns (new_config, note_or_None).

    A statistically averaged open subshell can hold less than one electron. The
    missing fraction is then taken from the other j of the same (n,l), so that
    the hole state still has exactly one electron less.
    """
    occ = config.get(key, 0.0)
    if occ <= _TOL:
        raise ValueError(f"No electron to remove from {label(key)}.")
    new = dict(config)
    if occ >= 1.0 - _TOL:
        new[key] = max(0.0, round(occ - 1.0, 3))
        return new, None
    n, l, two_j = key
    partner = (n, l, 4 * l - two_j)
    missing = round(1.0 - occ, 3)
    if config.get(partner, 0.0) < missing - _TOL:
        raise ValueError(f"Fewer than one electron in {n}{LETTERS[l]}; cannot make a hole.")
    new[key] = 0.0
    new[partner] = round(config[partner] - missing, 3)
    return new, (f"{label(key)} holds {occ:g} electron; {missing:g} of the hole was "
                 f"taken from {label(partner)}")


def as_dict(config: dict) -> dict:
    """JSON-friendly form."""
    return {label(k): config[k] for k in sorted(config)}
