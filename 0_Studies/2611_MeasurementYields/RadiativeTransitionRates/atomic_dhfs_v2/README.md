# Atomic bound-bound E1 transitions (RADIAL DHFS)

This is an initial general-purpose Python driver for calculating bound-bound
electric-dipole (E1) transitions into a specified K-, L-, or M-shell vacancy.
It uses the RADIAL 2018 Fortran DHFS program supplied in `radial/`.

## Model in this first version

* Neutral-atom ground-state configuration from the Python `mendeleev` package.
* By default, open non-relativistic shells are split statistically between
  `j=l-1/2` and `j=l+1/2`, in proportion to their degeneracies `2j+1`.
  This produces a spherical-average occupation, not a claim about the exact
  jj-coupled ground state. The previous sequential `low-j-first` split remains
  available for comparison. An explicit relativistic jj configuration can
  also be supplied as JSON.
* Self-consistent Dirac-Hartree-Fock-Slater potential, default exchange
  parameter alpha=1.5 (Slater). Use `--alpha 1.0` for the Kohn-Sham option
  implemented by RADIAL.
* The default potential is for the neutral atom. With `--potential initial-hole`,
  one electron is removed from the requested vacancy subshell and DHFS is
  recalculated self-consistently for that N-1 initial-hole configuration.
* E1-allowed donor subshells are generated using parity change and
  `|j_i-j_f| <= 1`; transitions with non-positive photon energy are discarded.
* The radial length-form matrix element is
  `integral r [P_f(r) P_i(r) + Q_f(r) Q_i(r)] dr`.
* The Einstein A coefficient is the single-electron subshell transition rate.
  Donor occupation is reported separately; the A coefficient is not multiplied
  by the donor occupation.

The original DHFS output `rwavefcts.dat` is retained in the work directory. The parser recognizes RADIAL's actual formatted shell headers (including the space in labels such as `1s 1/2`), and the CSV exporter is applied to the orbitals parsed from that file.
In addition, the Python driver exports every successfully parsed bound orbital
to an individual CSV file under `work/wavefunctions/`:

```text
work/
  transitions.json
  rwavefcts.dat
  wavefunctions/
    Au_1s1_2.csv
    Au_2s1_2.csv
    Au_2p1_2.csv
    Au_2p3_2.csv
    manifest.json
```

Each orbital CSV has a header and three columns:

* `r_a0`: radial coordinate in Bohr radii.
* `P_large_a0^(-1/2)`: large radial Dirac component.
* `Q_small_a0^(-1/2)`: small radial Dirac component.

The portable filename encodes the element, n, l, and `2j`; for example,
`Au_2p3_2.csv` represents the 2p3/2 orbital. The conventional orbital label
(e.g. `2p3/2`), occupation, eigenvalue, point count, and numerically integrated
radial norm are recorded in `manifest.json`. For a normalized bound orbital,
RADIAL's convention is integral `(P**2 + Q**2) dr = 1`. The manifest's
`radial_norm_integral` is included as a useful numerical check; deviations
from unity can reflect finite radial-grid extent and discretization.

The program also writes `transitions.json`.

## Vacancy labels

| Label | Subshell |
|---|---|
| `K` | 1s1/2 |
| `L1`, `L2`, `L3` | 2s1/2, 2p1/2, 2p3/2 |
| `M1` ... `M5` | 3s1/2, 3p1/2, 3p3/2, 3d3/2, 3d5/2 |

The input must identify the actual subshell (for example `L3`), not just the
principal shell letter `L` or `M`.

## Installation

Requirements:
* Python 3.10+
* `gfortran`
* Python packages in `requirements.txt`

From this directory:

```bash
python -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

## Run

Examples:

```bash
python atomic_transitions.py Au K
python atomic_transitions.py 79 L3
python atomic_transitions.py Fe M2 --alpha 1.5

# Compare the two open-shell jj occupation prescriptions
python atomic_transitions.py Fe M2 --occupation-model low-j-first

# Recalculate the potential with one electron removed from the target subshell
python atomic_transitions.py Au K --potential initial-hole

# Use a selected isotope mass (g/mol); use 0 for a point nucleus
python atomic_transitions.py Au K --nuclear-mass 196.96657

# Supply an explicit relativistic jj configuration
python atomic_transitions.py Fe K --configuration-file fe_jj.json
```

The first run compiles the DHFS executable with `gfortran`, creates a
self-consistent neutral-atom potential, and calculates all E1-allowed occupied
donor subshells that can fill the vacancy.

Options:

```bash
python atomic_transitions.py --help
```

### Open-shell occupation models

The default `--occupation-model statistical` distributes a non-relativistic
subshell occupation `N_l` according to

`N_(j=l-1/2) = N_l * (2l) / (4l+2)`

`N_(j=l+1/2) = N_l * (2l+2) / (4l+2)`.

For example, a `p^3` shell becomes `p1/2 = 1`, `p3/2 = 2`; a `d^6` shell
becomes `d3/2 = 2.4`, `d5/2 = 3.6`. Fractional occupations are accepted by
RADIAL DHFS and represent a spherical statistical average. Use
`--occupation-model low-j-first` to reproduce the earlier heuristic.

For configurations where reliable relativistic occupations are known, create a
JSON file such as:

```json
{
  "occupations": [
    {"n": 1, "l": 0, "two_j": 1, "occupation": 2},
    {"n": 2, "l": 0, "two_j": 1, "occupation": 2},
    {"n": 2, "l": 1, "two_j": 1, "occupation": 2},
    {"n": 2, "l": 1, "two_j": 3, "occupation": 2}
  ]
}
```

The list must include the complete neutral configuration and sum to `Z`.
Here `l=0,1,2,3` means s,p,d,f, and `two_j` is `2j`. Each subshell
occupation is checked against its capacity. The example is illustrative, not
a complete configuration for a particular element.

### Vacancy-potential options

* `--potential neutral` (default): calculate the neutral atom and use those
  orbitals for the transition.
* `--potential initial-hole`: subtract one electron from the specified vacancy
  subshell and recalculate DHFS for the initial N-1 hole configuration. The
  hole orbital is still solved and retained in the wavefunction output, even
  though its occupation is zero or reduced.

The initial-hole model is an improvement over the neutral potential, but it is
not the full relaxed emission energy. A fully state-specific treatment would
also calculate a separate final configuration with a vacancy in the donor
subshell and obtain the photon energy from a consistent total-energy
difference. This version does not yet do that. The transition matrix element
uses orbitals from one common DHFS potential.

### Nuclear model

By default, the driver's `mendeleev` atomic weight is passed to RADIAL, which
uses a finite Fermi nuclear charge distribution. `--nuclear-mass VALUE` lets
you replace it with an isotope-specific mass in g/mol. Setting it to `0`
selects RADIAL's point-nucleus model. This affects the nuclear charge
distribution; it is not an isotope-shift or nuclear-structure calculation.

The default work directory is `work/`. It contains `DHFS.in`, the DHFS output,
`rwavefcts.dat`, the solver log, `transitions.json`, and the per-orbital CSV
files plus manifest under `wavefunctions/`.

## Scope and known limitations

1. The bundled DHFS implementation accepts up to 50 relativistic subshells.
   The Python driver accepts elements Z=1...118 if their `mendeleev` electron
   configuration fits that limit; very heavy elements should be checked
   carefully against the DHFS model and nuclear input.
2. `--potential initial-hole` is a one-hole initial-state potential only. It
   does not calculate the separately relaxed final-hole state or a total-energy
   difference.
3. The statistical and low-j-first occupation prescriptions are approximations.
   For open-shell atoms, use a reliable explicit relativistic configuration
   when one is available; mendeleev's non-relativistic configuration alone
   cannot determine the true jj-coupled ground state.
4. Only E1 is implemented. M1 and E2 can be added through their own angular
   factors and radial operators.
5. The reported photon energy is the difference of DHFS one-electron
   eigenvalues. Relaxation, spectator-hole effects, correlation, QED,
   multiplet structure, and configuration interaction are not included.
6. Results should be validated against hydrogenic limits and published
   transition data before being treated as production-quality atomic data.

## Source

`radial/radial.f` and `radial/DHFS/DHFS.f` are the RADIAL 2018 source files
provided by the user. Keep the original authors' attribution and distribution
terms when redistributing or modifying them. The program is not affiliated
with the RADIAL authors or the `mendeleev` project.


## Wavefunction export validation

The CSV parser/exporter was tested against an actual RADIAL DHFS run using the
package's supplied neutral-gold input. It parsed 22 relativistic orbitals and
wrote one CSV per orbital. For the 1s1/2 orbital, the numerical integral of
`P(r)^2 + Q(r)^2` over the supplied radial grid was approximately 1.00006.
This is a parser/export test, not a validation of the transition rates.


### Configuration-parser compatibility

The configuration parser expands recursive noble-gas cores (for example, `[Kr]`),
accepts period or whitespace separators, and treats a missing occupation number
(e.g. `6s`) as one electron. It checks that the parsed occupations sum to the
requested atomic number before generating DHFS input. This supports mendeleev
strings such as `[Kr] 4d10 5s2 5p6.4f14 5d10 6s` for gold.


### Command-line progress and NumPy compatibility

The command-line program prints progress messages for configuration lookup, Fortran
compilation, DHFS execution, wavefunction parsing/export, and E1 line generation.
The messages are flushed immediately so they appear during a run.

The numerical integration helper supports both NumPy 1.x (`numpy.trapz`) and
NumPy 2.x (`numpy.trapezoid`), avoiding the removed `np.trapz` attribute in
recent NumPy releases.


### Added regression checks

The updated bundled RADIAL source compiles with `gfortran`. A representative
Fe initial-L3-hole input was also run through DHFS successfully; it converged
and wrote `rwavefcts.dat` with the target shell retained at reduced occupation.
This checks the DHFS input format and hole-configuration pathway, not the
accuracy of the transition rates.
