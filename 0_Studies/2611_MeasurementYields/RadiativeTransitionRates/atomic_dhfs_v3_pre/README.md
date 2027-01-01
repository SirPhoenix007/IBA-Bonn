# DHFS potentials and bound-bound E1 transitions (RADIAL)

Python driver around the RADIAL 2018 Fortran program DHFS (`radial/`). It builds
neutral, ionized or arbitrary electron configurations, solves them
self-consistently, and computes electric-dipole transitions into a K, L or M
vacancy with frozen or vacancy-relaxed orbitals.

`MANUAL.md` is the full reference for every option and which to use.
See `validation/VALIDATION.md` for how well it agrees with published data,
including the checks that fail.

## Installation

Python 3.10+, `gfortran`, and:

```bash
pip install -r requirements.txt
```

## Quick start

```bash
python atomic_transitions.py Au K                        # neutral, frozen orbitals
python atomic_transitions.py Au K --orbitals relaxed     # hole states solved separately
python atomic_transitions.py Au K --compare              # all orbital choices side by side
python atomic_transitions.py Fe --scf-only --charge 8    # potential of an ion
python atomic_transitions.py Fe --scf-only --config "[Ar] 3d7 4s1"
python atomic_transitions.py Fe K --config "1s1/2=1 2p3/2=1"
```

## Changes of behaviour from the first version

| Topic | Before | Now | To get the old behaviour |
|---|---|---|---|
| Open shells | low j filled first | statistical average | `--occupation-mode jj-lowest` |
| E1 operator | non-retarded length | retarded length | `--operator length` |
| Rate | per donor electron only | also per vacancy (`einstein_A_vacancy_s-1`) | `einstein_A_s-1` is still per electron |

**Use `einstein_A_vacancy_s-1` to compare with published X-ray rates.** The old
per-electron number differs from it by the factor
`q_donor × holes / (2j_vacancy + 1)`, which is 2 for Au Kα1.

## Configurations and occupations

The neutral ground state comes from `mendeleev`.

* `--occupation-mode average` (default): an nl shell with N electrons puts
  `N(2j+1)/(4l+2)` in each j subshell, rounded to the three decimals DHFS reads.
* `--occupation-mode jj-lowest`: fill j = l−1/2 first.
* `--occ "3d3/2=4 3d5/2=2"`: replace individual subshells.
* `--charge q`: positive ion, using mendeleev's ionization order.
* `--config`: any configuration, either `"[Ar] 3d5 4s1"` or explicit
  `"1s1/2=2 2s1/2=1 ..."`. Its electron count fixes the charge. A subshell
  given as `=0` is solved as an empty (virtual) orbital.

DHFS limits: 50 subshells, at most Z+1 electrons, 201–5000 grid points, outer
radius at least 75 a0. Anions may have no bound solution; the run then stops
with an error.

## Vacancy relaxation

For a vacancy v and donor d, starting from the reference configuration:

* initial state = reference minus one v electron
* final state = reference minus one d electron

Each is solved separately. `--orbitals` chooses what enters the integral:

| Choice | donor orbital from | vacancy orbital from |
|---|---|---|
| `frozen` (default) | reference | reference |
| `relaxed` | initial state | final state |
| `initial-hole` | initial state | initial state |
| `final-hole` | final state | final state |

`--energy auto` uses the eigenvalue difference for `frozen` and the total-energy
difference E(initial) − E(final) (ΔSCF) otherwise. `eigenvalue` or `delta-scf`
can be forced. Eigenvalue differences are always those of the reference.

If an averaged subshell holds less than one electron (Al 3p1/2 holds 1/3), the
rest of the hole is taken from the other j of the same nl. This is reported in
`notes`.

`relaxed` uses orbitals from two potentials, so they are not mutually
orthogonal. The many-electron overlap and exchange terms that this implies are
**not** included. `spectator_overlap_factor` is only a diagonal estimate and is
not applied. The two retarded gauges agree exactly only for a single potential.

## E1 operator and rates

`--operator` is `retarded-length` (default), `retarded-velocity` or `length`
(non-retarded). All three per-vacancy rates are stored in
`einstein_A_vacancy_by_operator_s-1`.

```
A_electron = (4/3) α³ ω³ S / (2j_donor + 1)                    atomic units
A_vacancy  = A_electron × q_donor × holes / (2j_vacancy + 1)
```

`total_E1_width_eV` sums the listed E1 lines only (no M1, E2 or Auger).

## Tabulated photon energies

`--energy-source xraylib` or `--energy-source xraydb` replaces the calculated
photon energy of each line by the library's value, in both the transition
integral and the omega^3 factor. The default is `calculated`.

```bash
pip install xraylib xraydb     # optional
python atomic_transitions.py Fe K --energy-source xraylib
```

* Neutral ground-state atoms only: rejected with `--charge`, `--config`, `--occ`.
* A line missing from the table keeps its calculated energy, with a note. Check
  `energy_source` on each line; the total width can mix both.
* `photon_energy_calculated_eV` and
  `einstein_A_vacancy_at_calculated_energy_s-1` are kept in the output.
* The tables are evaluated reference values, not necessarily direct
  measurements. The two libraries can differ by a few eV, unresolved doublets
  share one value, and xraydb's blends (e.g. M4,5) are used for both members.
* Rates obtained this way are not predictions of the model for the energy, and
  the length and velocity forms need no longer agree.

## Output

```text
work/
  build/                        compiled DHFS (shared)
  wavefunctions/
    Au/                         one folder per element
      261227_161530/            one folder per run (yymmdd_hhmmss, local time)
        orbital_files.json      which CSV files belong to which --orbitals choice
        manifest.json           list of the reference orbital files
        transitions.json        with --compare: the frozen-orbital model
        comparison.csv / .json  with --compare only
        states/reference/       DHFS.in, raw output, state.json, potential.csv,
          wavefunctions/        reference orbitals (r, P, Q)
        states/hole_1s1_2/ ...  same layout, one per hole state
```

Earlier runs are never overwritten; a second run within the same second gets
the suffix `_2`. `--scf-only` writes no `transitions.json`. Delete old run
folders yourself when you no longer need them.

`potential.csv` columns: r, rV total, nuclear, electronic, exchange (Hartree
atomic units) and the electron density.

## Tests and validation

```bash
python -m pytest tests                 # about 1 minute
python validation/validate.py          # about 25 minutes; rewrites VALIDATION.md
```

Reference values and their sources are in `validation/reference_data.json`.
`validate.py` exits with status 1 while any check is outside its limit, which is
currently the case.

## Changes to the Fortran

`radial/DHFS/DHFS.f` has one modification, marked `MODIFIED`: the special
treatment of one- and two-electron systems now counts *occupied* shells, so that
listing an empty orbital does not switch it off. `radial.f` and `elemnt.f` are
unchanged.

The driver also rejects runs that DHFS would report as successful: it exits with
status 0 after some fatal stops and ignores bound-state solver errors. Every
orbital is checked for grid length, sign of the energy, norm and node count.

## Not included

M1/E2, Auger rates, Breit and QED, multiplet structure, configuration
interaction, shake processes.

## Source

`radial/radial.f` and `radial/DHFS/` are the RADIAL 2018 sources supplied with
the project. Keep the original authors' attribution and distribution terms.
The project is not affiliated with the RADIAL authors or `mendeleev`.
