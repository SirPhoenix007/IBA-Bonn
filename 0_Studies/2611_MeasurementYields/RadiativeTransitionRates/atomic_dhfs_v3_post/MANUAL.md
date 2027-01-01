# Reference manual: atomic_transitions.py

DHFS atomic potentials and electric-dipole (E1) transitions into K, L and M
vacancies. Bracketed numbers such as [4] point to the references in section 12.

Contents: 1 Installation · 2 How a calculation works · 3 Command line ·
4 Options · 5 Combinations · 6 Which settings to use · 7 Output · 8 Python use ·
9 Examples · 10 Limits and errors · 11 Glossary · 12 References

## 1. Installation

Python 3.10 or newer and `gfortran`, then `pip install -r requirements.txt`.
`xraylib` and `xraydb` are needed only for `--energy-source`.

## 2. How a calculation works

1. **Reference configuration.** The neutral ground state from `mendeleev` [27],
   or an ion or custom configuration derived from your options.
2. **Self-consistent field.** RADIAL's DHFS program solves the Dirac equation
   for every subshell in a common potential [1–6].
3. **Hole states.** *Initial* = reference minus one electron in the vacancy
   subshell. *Final* = reference minus one electron in the donor subshell. They
   are solved only when the chosen options need them.
4. **Transition.** Photon energy and radial integral give the rate [11–14].

## 3. Command line

python atomic_transitions.py ELEMENT [VACANCY] [options]
`ELEMENT`: symbol or atomic number. `VACANCY`: `K`, `L1`–`L3` or `M1`–`M5`;
omit only with `--scf-only`.


| Label  | Subshell     | Label  | Subshell     |
| -------- | -------------- | -------- | -------------- |
| K      | 1s1/2        | M1     | 3s1/2        |
| L1     | 2s1/2        | M2, M3 | 3p1/2, 3p3/2 |
| L2, L3 | 2p1/2, 2p3/2 | M4, M5 | 3d3/2, 3d5/2 |

## 4. Options

### 4.1 Configuration

**`--charge q`** (default 0). Positive ion with q electrons removed in
mendeleev's ionization order (Fe²⁺ loses 4s before 3d). This is a ground-state
rule of thumb; for highly charged ions check the printed configuration or give
`--config`. Negative values are refused.

**`--config "..."`**. Replaces the ground state. Two notations:

* by nl shell: `"[Ar] 3d7 4s1"`; each shell is split using `--occupation-mode`;
* by relativistic subshell: `"1s1/2=2 2s1/2=1"`; used exactly as written.

The electron count sets the charge. A subshell written `=0` is solved as an
empty orbital. An excited configuration is simply one you write down.

**`--occupation-mode average|jj-lowest`** (default `average`). How an open nl
shell is divided between j = l−1/2 and j = l+1/2.

* `average`: in proportion to 2j+1, the statistical weight [8, 9]. Fe 3d⁶
  becomes 3d3/2 = 2.4, 3d5/2 = 3.6. It represents no single atomic level.
* `jj-lowest`: fills j = l−1/2 first (3d3/2 = 4, 3d5/2 = 2). This is the first
  version's behaviour. It can remove a line entirely (Al 3p3/2).

Ignored for the relativistic `--config` notation.

**`--occ "..."`**. Overrides single subshells after all of the above, for
example `--occ "3d3/2=4 3d5/2=2"`. It can change the total charge.

### 4.2 Transition model

**`--orbitals`** (default `frozen`): which self-consistent potential supplies
each orbital in the radial integral.


| Value          | Donor orbital | Vacancy orbital | Meaning                                |
| ---------------- | --------------- | ----------------- | ---------------------------------------- |
| `frozen`       | reference     | reference       | no response to the hole [17]           |
| `relaxed`      | initial state | final state     | each orbital from the state holding it |
| `initial-hole` | initial       | initial         | both see the vacancy before emission   |
| `final-hole`   | final         | final           | both see the hole after emission       |

`relaxed` mixes two potentials, so its orbitals are not mutually orthogonal and
the resulting overlap and exchange terms [18] are missing. Despite its name it
is **not** the most accurate choice (section 6).

**`--energy auto|eigenvalue|delta-scf`** (default `auto`).

* `eigenvalue`: difference of the reference orbital energies (Koopmans-like [17]).
* `delta-scf`: total energy of the initial state minus that of the final state
  [16].
* `auto`: `eigenvalue` for `frozen`, `delta-scf` for the other three.

**`--energy-source calculated|xraylib|xraydb`** (default `calculated`). Replaces
the photon energy by a tabulated one [21–23], in both the integral and the ω³
factor. Neutral ground-state atoms only. Lines absent from the table keep the
calculated energy and say so.

**`--operator`** (default `retarded-length`).

* `retarded-length`: relativistic E1 with retardation, length (Babushkin)
  gauge [11–13].
* `retarded-velocity`: same, velocity (Coulomb) gauge. It equals the length
  form when both orbitals come from one potential **and** the photon energy is
  their eigenvalue difference.
* `length`: long-wavelength dipole without retardation. Poor for heavy atoms
  (Au Kα1 about 15 % high).

All three rates are always saved in the JSON output.

### 4.3 What to run

**`--compare`**: all four orbital choices for every line; writes
`comparison.csv`, `.json` and the frozen model as `transitions.json`.

**`--scf-only`**: only the potential and orbitals of the reference
configuration.

### 4.4 Numerics


| Option         | Default | Meaning                                                         |
| ---------------- | --------- | ----------------------------------------------------------------- |
| `--alpha`      | 1.5     | Exchange factor: 1.5 Slater [3], 1.0 Kohn–Sham [4]             |
| `--grid`       | 1200    | Radial points, 201–5000. Fe and Au are converged at 600        |
| `--rmax`       | 75      | Outer radius in a0, at least 75                                 |
| `--workdir`    | `work`  | Base output folder. Each run gets its own subfolder (section 7) |
| `--radial-dir` | bundled | Folder with`DHFS.f`                                             |

## 5. Combinations


| Combination                                                                           | Result                                                         |
| --------------------------------------------------------------------------------------- | ---------------------------------------------------------------- |
| `--charge` with `--config`                                                            | refused                                                        |
| `--energy-source xraylib/xraydb` with `--charge`, `--config`, `--occ` or `--scf-only` | refused                                                        |
| `--compare` with `--orbitals`, `--energy` or `--scf-only`                             | refused                                                        |
| `--energy-source` table with `--energy`                                               | table wins;`--energy` only sets the recorded calculated energy |
| `--config` in relativistic notation with `--occupation-mode`                          | mode ignored                                                   |
| `--scf-only` with vacancy, `--orbitals`, `--operator`                                 | ignored                                                        |
| `--orbitals final-hole` or `initial-hole` with defaults                               | uses ΔSCF energy                                              |

## 6. Which settings to use

### 6.1 What was measured

Mean (and largest) absolute deviation from Scofield's K-shell rates [10] for
Ar, Fe, Cu, Ag and Au, α = 1.5. Reproduce with
`python validation/benchmark_options.py`.


| Orbitals     | Energy                   | Operator          | Kα %         | Kβ %         |
| -------------- | -------------------------- | ------------------- | --------------- | --------------- |
| final-hole   | ΔSCF                    | retarded-length   | **0.2** (0.5) | 8.2 (14.2)    |
| initial-hole | ΔSCF                    | retarded-length   | 0.4 (1.0)     | 7.5 (9.6)     |
| final-hole   | xraylib                  | retarded-length   | 0.6 (1.4)     | 8.8 (14.6)    |
| initial-hole | xraylib                  | retarded-length   | 0.6 (1.5)     | 8.1 (9.9)     |
| frozen       | ΔSCF                    | retarded-length   | 1.6 (3.9)     | 11.2 (23.1)   |
| frozen       | xraylib                  | retarded-length   | 2.4 (4.2)     | 11.8 (23.4)   |
| frozen       | eigenvalue (**default**) | retarded-length   | 3.5 (6.8)     | 12.6 (25.3)   |
| relaxed      | ΔSCF                    | retarded-length   | 4.1 (7.6)     | 5.0 (7.1)     |
| initial-hole | ΔSCF                    | retarded-velocity | 4.5 (8.2)     | **2.6** (4.5) |
| relaxed      | ΔSCF                    | retarded-velocity | 4.9 (9.0)     | 2.7 (4.7)     |
| frozen       | eigenvalue               | length            | 5.4 (15.4)    | 13.7 (25.5)   |

`xraydb` gives the same figures as `xraylib` to within 0.1.

### 6.2 Recommendations


| Goal                                 | Command options                                                              |
| -------------------------------------- | ------------------------------------------------------------------------------ |
| Kα rates                            | `--orbitals final-hole`                                                      |
| Kβ (K–M) rates                     | `--orbitals initial-hole --operator retarded-velocity`                       |
| Ions or custom configurations        | as above, calculated energies (not benchmarked)                              |
| Comparable with the first version    | `--occupation-mode jj-lowest --operator length` (rates are `einstein_A_s-1`) |
| Seeing how model-dependent a line is | `--compare`                                                                  |

Keep `--alpha 1.5`: with 1.0 the eigenvalue energies are much worse, and the
best ΔSCF results are about the same.

### 6.3 How far to trust this

* Scofield's values are themselves calculations [10], not measurements.
  Agreement means consistency with that theory, not proven accuracy.
* The "best" rows were picked from many combinations after seeing the results,
  on five elements. Some of the agreement is likely cancellation: Kα and Kβ
  prefer different settings.
* Only K vacancies were benchmarked. L and M results, ions and custom
  configurations have **no rate validation**.
* The difference between sensible choices (for example final-hole against
  initial-hole, length against velocity) is a rough guide to model uncertainty,
  not an error bar.

### 6.4 Energies

Calculated Kα1 energy minus tabulated, in eV (α = 1.5):


|            | Ar   | Fe   | Cu   | Ag   | Au   |
| ------------ | ------ | ------ | ------ | ------ | ------ |
| eigenvalue | −27 | −41 | −42 | −23 | +234 |
| ΔSCF      | +4   | +9   | +15  | +71  | +397 |

Breit and QED corrections [19, 20] are not included. For an energy you intend
to quote, use the tabulated value [21].

## 7. Output

Every run writes to its own folder:

```text
work/
  wavefunctions/
    Au/                         one folder per element
      261227_161530/            one folder per run (yymmdd_hhmmss, local time)
        orbital_files.json      which CSV files belong to which --orbitals choice
        manifest.json           list of the reference orbital files
        transitions.json        with --compare: the frozen-orbital model
        comparison.csv / .json  with --compare only
        states/reference/       state.json, potential.csv,
          wavefunctions/        reference orbitals (r, P, Q)
        states/hole_1s1_2/ ...  same layout, one per hole state
```
Earlier runs are never overwritten; a second run within the same second gets
the suffix `_2`. `--scf-only` writes no `transitions.json`. After each successful SCF calculation, the raw DHFS input/output files and
temporary Fortran build are deleted automatically. The Python-generated JSON
and CSV files, orbital data, and directory structure are retained. Failed
calculations keep their raw DHFS files and log to aid debugging. Delete old run
folders yourself when you no longer need them.

### 7.1 Orbital files for each `--orbitals` option

For a transition from donor subshell **d** into vacancy **v** (Au Kα1: d = 2p3/2,
v = 1s1/2). Paths are relative to the run folder; `El` is the element symbol.


| `--orbitals`   | Donor orbital d                           | Vacancy orbital v                         | Hole states needed |
| ---------------- | ------------------------------------------- | ------------------------------------------- | -------------------- |
| `frozen`       | `states/reference/wavefunctions/El_d.csv` | `states/reference/wavefunctions/El_v.csv` | none               |
| `relaxed`      | `states/hole_v/wavefunctions/El_d.csv`    | `states/hole_d/wavefunctions/El_v.csv`    | both               |
| `initial-hole` | `states/hole_v/wavefunctions/El_d.csv`    | `states/hole_v/wavefunctions/El_v.csv`    | v                  |
| `final-hole`   | `states/hole_d/wavefunctions/El_d.csv`    | `states/hole_d/wavefunctions/El_v.csv`    | d                  |

Au Kα1 (folder and file names write j = 3/2 as `3_2`):


| `--orbitals`   | 2p3/2 file                                     | 1s1/2 file                                     |
| ---------------- | ------------------------------------------------ | ------------------------------------------------ |
| `frozen`       | `states/reference/wavefunctions/Au_2p3_2.csv`  | `states/reference/wavefunctions/Au_1s1_2.csv`  |
| `relaxed`      | `states/hole_1s1_2/wavefunctions/Au_2p3_2.csv` | `states/hole_2p3_2/wavefunctions/Au_1s1_2.csv` |
| `initial-hole` | `states/hole_1s1_2/wavefunctions/Au_2p3_2.csv` | `states/hole_1s1_2/wavefunctions/Au_1s1_2.csv` |
| `final-hole`   | `states/hole_2p3_2/wavefunctions/Au_2p3_2.csv` | `states/hole_2p3_2/wavefunctions/Au_1s1_2.csv` |

**Let `orbital_files.json` choose.** It lists these paths for every line of the
run and every option. Use it rather than building names by hand: if two hole
configurations are identical (possible for open shells such as Al 3p), they are
solved once and share one folder.

A run calculates only the hole states it needs, so other options may show
`"available": false`. `--compare` makes all four available. The default
`frozen` run has no hole folders at all.

```python
import json, pathlib, numpy as np
run = pathlib.Path("work/wavefunctions/Au/261227_161530")   # your run folder
index = json.loads((run / "orbital_files.json").read_text())
line = next(t for t in index["transitions"] if t["from"] == "2p3/2" and t["to"] == "1s1/2")
files = line["setups"]["final-hole"]
r, P_d, Q_d = np.loadtxt(run / files["donor_file"], delimiter=",", skiprows=1, unpack=True)
r, P_v, Q_v = np.loadtxt(run / files["vacancy_file"], delimiter=",", skiprows=1, unpack=True)
```
Orbitals taken from two different folders (`relaxed`) are not mutually
orthogonal. The index holds files only; photon energies are in
`transitions.json` or `comparison.csv`.

Fields of each transition:


| Field                                         | Meaning                                        |
| ----------------------------------------------- | ------------------------------------------------ |
| `from`, `to`                                  | donor and vacancy subshell                     |
| `photon_energy_eV`, `energy_source`           | energy used and where it came from             |
| `photon_energy_calculated_eV`                 | model energy, always kept                      |
| `einstein_A_vacancy_s-1`                      | **rate per vacancy; compare this with tables** |
| `einstein_A_s-1`                              | rate per donor electron into an empty subshell |
| `einstein_A_vacancy_by_operator_s-1`          | per vacancy, all three operators               |
| `einstein_A_vacancy_at_calculated_energy_s-1` | rate before any table energy                   |
| `line_strength_au`, `radial_integral_au`      | S and R in atomic units                        |
| `oscillator_strength_absorption`              | absorption f value                             |
| `spectator_overlap_factor`                    | `relaxed` only; diagnostic, **not applied**    |

`total_E1_width_eV` is ħ times the sum of the listed E1 rates. It is not the
full level width: Auger decay [24] and M1/E2 are absent.

## 8. Python use

```python
import atomic_transitions as at
res = at.calculate(26, "K", orbitals="final-hole", quiet=True)
for t in res["transitions"]:
    print(t["from"], t["photon_energy_eV"], t["einstein_A_vacancy_s-1"])
cmp = at.compare(26, "K", quiet=True)
```
`calculate` accepts `charge`, `config`, `occupation_mode`, `overrides` (the
`--occ` string), `orbitals`, `energy`, `operator`, `energy_source`, `alpha`,
`nr` (the grid), `rmax`, `workdir`. Pass one `at.Atom(z, ...)` as `atom=` to
reuse solved states; its `alpha`, `nr` and `workdir` then apply. A reused
`Atom` keeps one run folder until the reference configuration changes.
`calculate` returns the folder as `run_directory`; `transitions.json` is
written by the command line only.

## 9. Examples

```bash
python atomic_transitions.py Fe K --orbitals final-hole
python atomic_transitions.py Au K --compare
python atomic_transitions.py Au L3 --orbitals final-hole
python atomic_transitions.py Fe K --energy-source xraylib
python atomic_transitions.py Fe --scf-only --charge 8
python atomic_transitions.py Fe K --config "1s1/2=1 2p3/2=1"
python atomic_transitions.py Al K --occ "3p1/2=1 3p3/2=0"
```
### 9.1 Batch runs (Linux, macOS)

`run_shells.sh` runs several shells of one atom, one after another:

```bash
./run_shells.sh ATOM WORKDIR SHELL [SHELL ...] [-- PROGRAM OPTIONS]
./run_shells.sh Au ~/atomic_results K L2 L3 -- --orbitals final-hole
```
Each shell gets its own run folder. Logs and a summary listing those folders go
to `WORKDIR/logs/`. A failed shell does not stop the others; the exit status is
then 1. Set `PYTHON` to use a particular interpreter.

On Windows `cmd`, use `run_shells.bat` with the same arguments:

```bat
run_shells.bat Au C:\atomic_results K L2 L3 -- --orbitals final-hole
```
It prints a summary but writes no log files. `python` and `gfortran` must be on
`PATH`. The batch file and the program have not been tested on Windows.

## 10. Limits and errors

* At most 50 subshells and Z+1 electrons. Anions may not converge.
* Elements up to Z = 118; data beyond the usual tables are untested.
* Optical transitions of excited atoms (such as sodium D) cannot be set up from
  the command line, which only fills K, L or M holes. `validation/validate.py`
  shows how to do it from Python.
* No M1/E2, Auger, multiplet structure, configuration interaction or shake.
* `error: ... did not finish` or `failed to converge`: inspect
  `dhfs_stdout.txt` in the state folder.
* `No occupied subshell can fill ...`: the configuration has no E1 donor.

## 11. Glossary


| Term                                               | Meaning here                                                          | Ref.       |
| ---------------------------------------------------- | ----------------------------------------------------------------------- | ------------ |
| DHFS (Dirac–Hartree–Fock–Slater)                | relativistic self-consistent field with local exchange                | 5, 6       |
| Dirac orbital, P, Q, κ                            | large and small radial components; κ labels l and j                  | 7, 12      |
| Relativistic subshell, jj coupling                 | (n, l, j) holding 2j+1 electrons                                      | 7, 14      |
| Statistical-average (2j+1-weighted) j filling      | open shell shared by statistical weight                               | 8, 9       |
| Slater exchange, α                                | local exchange ∝ α ρ^(1/3)                                         | 3, 4       |
| Latter tail correction                             | forces the correct potential far from the atom                        | 6          |
| Finite nucleus                                     | Fermi charge distribution, sized from the atomic weight (DHFS source) | 2          |
| Self-interaction rule                              | special exchange for one or two electrons in one shell (DHFS source)  | 2          |
| Vacancy, hole state                                | configuration with one electron missing                               | 16         |
| Frozen orbitals                                    | same orbitals before and after                                        | 17         |
| Relaxed hole, orbital relaxation                   | orbitals re-solved with the hole present                              | 16         |
| Initial-hole / final-hole                          | names used by this program for one-potential choices                  | —         |
| Koopmans (eigenvalue) energy                       | difference of orbital energies                                        | 17         |
| ΔSCF                                              | difference of two self-consistent total energies                      | 16         |
| Non-orthogonality, overlap terms                   | corrections when initial and final orbitals differ                    | 18         |
| Spectator overlap, shake                           | response of electrons that do not jump                                | 18, 25     |
| E1, Einstein A, line strength, oscillator strength | dipole decay rate and related measures                                | 14, 15     |
| Retardation; length and velocity gauge             | finite-wavelength factors; two equivalent forms for exact orbitals    | 11, 12, 13 |
| Breit interaction, QED                             | corrections omitted here                                              | 19, 20     |
| Kα, Kβ; KL3, KM3                                 | Siegbahn and level names of X-ray lines                               | 21         |
| Fluorescence yield, Auger                          | competing decay, not computed                                         | 24         |

## 12. References

✓ = bibliographic details confirmed against a source while writing this manual.
† = given from background knowledge; verify before citing. A ✓ confirms the
citation exists, not that each paper was read.

1. ✓ F. Salvat, R. Mayol, Comput. Phys. Commun. 62, 65 (1991).
2. ✓ F. Salvat, J. M. Fernández-Varea, W. Williamson Jr., Comput. Phys. Commun.
   90, 151 (1995); F. Salvat, J. M. Fernández-Varea, *RADIAL*, Univ. Barcelona
   report (2018). Listed in `radial.f`.
3. † J. C. Slater, Phys. Rev. 81, 385 (1951).
4. † W. Kohn, L. J. Sham, Phys. Rev. 140, A1133 (1965).
5. † D. Liberman, J. T. Waber, D. T. Cromer, Phys. Rev. 137, A27 (1965).
6. † R. Latter, Phys. Rev. 99, 510 (1955).
7. ✓ I. P. Grant, *Relativistic Quantum Theory of Atoms and Molecules*,
   Springer (2006).
8. † I. P. Grant, Adv. Phys. 19, 747 (1970).
9. ✓ I. P. Grant et al., Comput. Phys. Commun. 21, 207 (1980).
10. ✓ J. H. Scofield, Phys. Rev. A 9, 1041 (1974).
11. † I. P. Grant, J. Phys. B 7, 1458 (1974).
12. ✓ W. R. Johnson, *Atomic Structure Theory*, Springer (2007).
13. † F. A. Babushkin, Acta Phys. Pol. 25, 749 (1964).
14. ✓ R. D. Cowan, *The Theory of Atomic Structure and Spectra*, Univ.
    California Press (1981).
15. ✓ J. H. Scofield, At. Data Nucl. Data Tables 14, 121 (1974).
16. † P. S. Bagus, Phys. Rev. 139, A619 (1965).
17. † T. Koopmans, Physica 1, 104 (1934).
18. † P.-O. Löwdin, Phys. Rev. 97, 1474 (1955).
19. † G. Breit, Phys. Rev. 34, 553 (1929).
20. † P. J. Mohr, G. Plunien, G. Soff, Phys. Rep. 293, 227 (1998) (QED in heavy atoms).
21. ✓ R. D. Deslattes et al., Rev. Mod. Phys. 75, 35 (2003).
22. † T. Schoonjans et al., Spectrochim. Acta B 66, 776 (2011) (xraylib).
23. ✓ W. T. Elam, B. D. Ravel, J. R. Sieber, Radiat. Phys. Chem. 63, 121 (2002)
    (basis of xraydb).
24. ✓ W. Bambynek et al., Rev. Mod. Phys. 44, 716 (1972).
25. † T. A. Carlson et al., Phys. Rev. 169, 27 (1968).
26. ✓ J. H. Scofield, Phys. Rev. A 10, 1507 (1974) (further reading on L-shell
    rates).
27. † L. M. Mentel, `mendeleev`, Python package of element properties.
