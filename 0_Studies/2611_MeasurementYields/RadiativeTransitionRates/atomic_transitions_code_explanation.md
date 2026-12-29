# Complete implementation guide: `atomic_transitions.py`

## 1. Goal

`atomic_transitions.py` is a Python driver around the bundled RADIAL 2018 Fortran DHFS program. It accepts an element and a vacancy subshell, constructs a neutral-atom configuration, runs a self-consistent DHFS calculation, exports the bound radial orbitals, and evaluates the E1-allowed bound–bound emission channels that can fill the selected vacancy.

Example commands:

```bash
py atomic_transitions.py Au K
py atomic_transitions.py 79 L3
py atomic_transitions.py Fe M2 --alpha 1.5
```

The implementation is an initial research code. It should be treated as a reproducible computational starting point, not yet as validated production atomic data.

## 2. Overall execution sequence

For a command such as `py atomic_transitions.py Au K`, the sequence is:

1. Parse command-line arguments.
2. Convert the element symbol or atomic number into \(Z\).
3. Query `mendeleev` for the neutral ground-state electron configuration and atomic weight.
4. Expand and parse the electron configuration.
5. Split non-relativistic subshell occupations into relativistic \(j\)-resolved subshells.
6. Check that the requested K/L/M vacancy subshell exists in the neutral configuration.
7. Generate the fixed-format DHFS input deck `DHFS.in`.
8. Compile the Fortran DHFS program with `gfortran` if the executable is not otherwise managed.
9. Run DHFS in the work directory.
10. Parse `rwavefcts.dat` into orbital records.
11. Export every parsed occupied orbital as a CSV and write `manifest.json`.
12. Generate E1-allowed donor-to-vacancy transitions.
13. Calculate radial/angular matrix elements, line strengths, oscillator strengths, and Einstein \(A\) coefficients.
14. Write `transitions.json` and print a summary.

## 3. Dependencies and constants

The Python file imports:

- `argparse`: command-line interface;
- `dataclasses.dataclass`: structured orbital records;
- `pathlib.Path`: filesystem paths;
- `re`: configuration and DHFS-output parsing;
- `subprocess`: compilation and execution of Fortran;
- `shutil`: executable lookup and file copying;
- `json`: machine-readable outputs;
- `numpy`: arrays, interpolation, integration, and CSV writing;
- `mendeleev.element`: element data and neutral configuration;
- `sympy.physics.wigner.wigner_3j`: angular-momentum coefficient for E1.

The constants are:

```python
HARTREE_EV = 27.211386245988
ALPHA_FS = 7.2973525693e-3
ATOMIC_TIME_S = 2.4188843265864e-17
C_LIGHT_AU = 1.0 / ALPHA_FS
```

They are respectively the Hartree-to-eV conversion, fine-structure constant, atomic unit of time in seconds, and speed of light in atomic units. In this version `C_LIGHT_AU` is defined for reference but is not used later in the rate expression.

## 4. Data structures

### `Orbital`

The dataclass stores one relativistic subshell:

| Attribute | Meaning |
|---|---|
| `n` | principal quantum number |
| `l` | orbital angular momentum |
| `two_j` | twice total angular momentum |
| `occupation` | number of electrons in this subshell |
| `energy_eh` | one-electron eigenvalue in Hartree |
| `r` | radial grid in Bohr radii |
| `p` | large radial Dirac component |
| `q` | small radial Dirac component |

Properties:

- `j` returns `two_j / 2`.
- `label` returns a spectroscopic label such as `2p3/2`.

## 5. Function-by-function explanation

### 5.1 `_integrate_trapezoid(y, x)`

Numerically integrates sampled data using the trapezoidal rule. It first looks for `numpy.trapezoid`, the modern NumPy function. If unavailable, it falls back to `numpy.trapz`, which supports older NumPy versions.

This compatibility helper was added because `np.trapz` is absent in newer NumPy releases.

### 5.2 `VACANCIES` and `LETTERS`

`VACANCIES` maps user-facing vacancy labels to `(n, l, 2j)`:

| Input | Orbital | Tuple |
|---|---|---|
| `K` | \(1s_{1/2}\) | `(1,0,1)` |
| `L1` | \(2s_{1/2}\) | `(2,0,1)` |
| `L2` | \(2p_{1/2}\) | `(2,1,1)` |
| `L3` | \(2p_{3/2}\) | `(2,1,3)` |
| `M1` | \(3s_{1/2}\) | `(3,0,1)` |
| `M2` | \(3p_{1/2}\) | `(3,1,1)` |
| `M3` | \(3p_{3/2}\) | `(3,1,3)` |
| `M4` | \(3d_{3/2}\) | `(3,2,3)` |
| `M5` | \(3d_{5/2}\) | `(3,2,5)` |

The code deliberately requires the subshell label, such as `L3`, rather than the ambiguous shell letter `L`.

`LETTERS` maps integer \(l\) values to spectroscopic letters (`s`, `p`, `d`, `f`, ...).

### 5.3 `_expand_noble_gas_notation(conf, _seen=None)`

`mendeleev` may return configurations with a noble-gas core, e.g. `[Kr] ...`. This function recursively replaces the bracketed core by that element's own electron configuration. `_seen` prevents recursive cycles.

The recursion is necessary because the noble-gas configuration can itself contain a noble-gas core.

### 5.4 `_parse_electron_configuration(conf)`

Parses the expanded configuration into a dictionary keyed by `(n,l)` with occupation as the value.

For example, a token such as `3p6` becomes `(3,1): 6`. A token such as `6s` with no explicit number is interpreted as one electron, matching the configuration string style encountered in `mendeleev`.

Both spaces and periods are treated as separators. A residue check rejects unexpected characters instead of silently ignoring them.

The function returns both the parsed dictionary and the expanded configuration string for diagnostics.

### 5.5 `_neutral_configuration(z)`

Calls `mendeleev.element(z)`, obtains `el.econf`, parses it, and checks that the sum of occupations equals \(Z\). This prevents an incomplete or malformed configuration from silently reaching the Fortran program.

It then splits each non-relativistic \((n,l)\) shell into relativistic subshells:

- \(l=0\): only \(j=1/2\);
- \(l>0\): fill \(j=l-1/2\) first, up to capacity \(2l\), then \(j=l+1/2\), up to capacity \(2l+2\).

It returns the `mendeleev` element object and a list of `(n,l,2j,occupation)` tuples.

**Important approximation:** the low-\(j\)-first split is a simple spherical jj assignment. It is not a rigorous term-resolved treatment of open shells. Neutral configurations for transition metals, lanthanides, actinides, and other open-shell atoms may require a more careful occupation prescription for high-accuracy work.

### 5.6 `_dhfs_input(el, shells, alpha=1.5, rmax=75.0, nr=1200)`

Creates the fixed-format input deck expected by `DHFS.f`.

The generated input contains:

- title and element symbol;
- nuclear charge \(Z\);
- number of relativistic subshells;
- one line per subshell with \(n,l,2j\), and occupation;
- atomic weight;
- exchange parameter \(\alpha\);
- outer radial radius;
- radial grid point count and energy unit (`Eh`).

The atomic weight is passed to DHFS as the nuclear mass parameter. In this DHFS source, a positive value selects a finite Fermi nuclear charge distribution.

The default exchange parameter is 1.5 (Slater). The source also identifies 1.0 as its Kohn–Sham option.

### 5.7 `_compile_dhfs(source_dir, workdir)`

Compiles the Fortran DHFS executable:

1. Checks that `gfortran` is available on `PATH`.
2. Copies `radial.f`, `DHFS.f`, and `elemnt.f` into the work directory.
3. Invokes `gfortran` with optimization and fixed-form line-length options.
4. Returns the executable path.

The compiler command is:

```text
gfortran -O2 -ffixed-line-length-none -o dhfs DHFS.f
```

The DHFS source includes the RADIAL implementation. Compilation failures raise a Python exception. The executable is built in the work directory, so the project source tree is not modified by the build step.

### 5.8 `_read_wavefunctions(path)`

Parses the RADIAL DHFS output file `rwavefcts.dat`.

It scans for shell header lines containing the shell label and quantum numbers. For each shell it:

- reads the principal quantum number \(n\), \(l\), and `2j`;
- searches the following comment lines for the eigenvalue in Hartree;
- reads numeric rows containing radius, \(P\), and \(Q\);
- stores the data in a dictionary keyed by `(n,l,2j)`.

The returned record for each shell is `(energy, r_array, p_array, q_array)`.

The parser is intentionally tied to the formatted output header used by the supplied RADIAL DHFS version. If a different RADIAL release changes its text format, this parser may need adjustment.

### 5.9 `_orbital_filename(symbol, orbital)`

Creates a filesystem-safe filename from the element and orbital quantum numbers. For example, the Au \(2p_{3/2}\) orbital becomes:

```text
Au_2p3_2.csv
```

The label in the manifest retains the conventional `2p3/2` form.

### 5.10 `_export_wavefunctions(orbitals, symbol, output_dir)`

Exports every orbital parsed from DHFS into its own CSV file.

CSV columns:

- `r_a0`: radius in Bohr radii;
- `P_large_a0^(-1/2)`: large radial component;
- `Q_small_a0^(-1/2)`: small radial component.

It calculates the numerical norm

\[
N_{n\kappa}=\int \left(P_{n\kappa}(r)^2+Q_{n\kappa}(r)^2\right)\,dr
\]

using `_integrate_trapezoid`. For a normalized bound orbital this should be close to one, subject to finite-grid and discretization effects.

It also writes `manifest.json`, recording element, units, component meanings, normalization convention, and per-orbital metadata: filename, label, \(n,l,2j\), occupation, eigenvalue, number of radial points, and calculated norm.

The CSVs are the reusable radial data for later transition-integral programs. Keep the two orbitals in a transition from the same DHFS run so that they share a common potential/model.

### 5.11 `_reduced_c1(jf, ji)`

Calculates the reduced angular matrix element of the rank-one spherical tensor \(C^1\), using a Wigner 3-j symbol from SymPy.

It first rejects \(|j_f-j_i|>1\), then evaluates the angular coefficient with the convention encoded in the function.

This is the angular factor used by the current E1 transition implementation. Angular phase conventions matter when comparing signed matrix elements between codes, although rates depend on the squared magnitude.

### 5.12 `_parity(lf, li)`

Returns \((-1)^{l_f+l_i}\), which is the product of the initial and final orbital parities. It is defined in this source but is not called by the current transition loop; the loop directly checks whether `(li + lf) % 2` is odd.

### 5.13 `_progress(message)`

Prints a progress line prefixed with `[atomic-dhfs]` and uses `flush=True`, so the user sees the message immediately rather than waiting for the output buffer to flush.

### 5.14 `calculate(...)`

This is the main calculation function.

Arguments:

- `z`: atomic number;
- `vacancy`: one of `K`, `L1`–`L3`, `M1`–`M5`;
- `radial_dir`: directory containing `DHFS.f` and `elemnt.f` (with `radial.f` in its parent);
- `workdir`: output/build directory;
- `alpha`: exchange parameter, default 1.5;
- `rmax`: outer radius, default 75 Bohr;
- `nr`: requested radial grid count, default 1200.

Main stages:

**Input validation.** It checks the vacancy label and \(1\le Z\le118\).

**Configuration.** It calls `_neutral_configuration`, limits the number of relativistic subshells to the 50-shell capacity in this DHFS build, and checks that the target vacancy subshell exists in the neutral configuration and has nonzero neutral occupation.

This last check means the code currently requires the subshell to be occupied in the neutral atom. It does not accept a vacancy label for a subshell that is empty in the neutral ground state.

**Fortran input and run.** It compiles DHFS, writes `DHFS.in`, executes the program with that input on standard input, and captures stdout/stderr in `dhfs_stdout.txt`. A nonzero process return code raises an error. It then requires `rwavefcts.dat`.

**Orbital parsing.** It parses all output orbitals and associates each with its neutral occupation. It checks that the requested target orbital was actually returned.

**Wavefunction export.** It writes all parsed orbitals as CSV and a manifest.

**Transition generation.** The selected target orbital is the final state \(f\), and each other occupied orbital is considered as a possible initial donor \(i\). The code applies the E1 conditions:

- parity changes: \(l_i+l_f\) is odd;
- angular momentum: \(|j_i-j_f|\le1\);
- the transition must have positive photon energy;
- the reduced angular coefficient must be nonzero.

The code does not multiply the Einstein \(A\) coefficient by donor occupation. It reports donor occupation separately. Thus \(A\) is a single-electron subshell transition rate, not the total line rate summed over all donor electrons.

**Radial integral.** If the two orbitals use different radial grids, the initial orbital components are interpolated onto the final orbital's grid. The current length-form radial integral is

\[
R_{fi}=\int_0^\infty r\left[P_f(r)P_i(r)+Q_f(r)Q_i(r)\right]\,dr.
\]

Numerically it is evaluated by trapezoidal integration on the final orbital grid.

**Line strength and rate.** The code combines the radial integral with the reduced angular coefficient:

\[
M_{fi}=\langle \kappa_f\|C^1\|\kappa_i\rangle R_{fi},
\qquad S_{fi}=|M_{fi}|^2.
\]

With photon energy \(\omega=E_i-E_f>0\) in Hartree, it calculates

\[
A_{i\to f}^{(\mathrm{a.u.})}
=\frac{4}{3}\alpha_{\rm fs}^3
\frac{\omega^3 S_{fi}}{2j_i+1},
\]

and converts to s\(^{-1}\) by dividing by the atomic unit of time.

The oscillator-strength field is calculated as

\[
f_{\rm abs}=\frac{2}{3}
\frac{\omega S_{fi}}{2j_f+1}.
\]

The exact angular normalization and the relationship between this reduced matrix element, line strength, oscillator strength, and rate should be independently checked against the convention used in the target reference (especially Scofield) before treating the numerical rates as final.

The function sorts the results by photon energy and returns a dictionary with element metadata, model description, warning about the neutral potential, transitions, wavefunction output paths, and work directory.

### 5.15 `main()`

Defines the command-line interface with `argparse`.

Positional arguments:

- `element`: chemical symbol or atomic number;
- `vacancy`: vacancy label.

Optional arguments:

- `--radial-dir`: defaults to `radial/DHFS`;
- `--workdir`: defaults to `work`;
- `--alpha`: defaults to 1.5;
- `--grid`: defaults to 1200.

It converts an element symbol through `mendeleev` if necessary, prints progress, calls `calculate`, prints a transition table, writes `transitions.json`, and reports the wavefunction export directory.

The final `if __name__ == "__main__": main()` block ensures that `main` runs when the file is executed as a script but not when it is imported as a Python module.

## 6. Output files

A typical work directory is:

```text
work/
  DHFS.in
  dhfs
  DHFS.f
  radial.f
  elemnt.f
  dhfs_stdout.txt
  dhfs.dat
  rwavefcts.dat
  transitions.json
  wavefunctions/
    Au_1s1_2.csv
    Au_2s1_2.csv
    Au_2p1_2.csv
    Au_2p3_2.csv
    ...
    manifest.json
```

The exact set of files depends on the DHFS executable and run options.

`transitions.json` contains the transition table plus model and output metadata. `rwavefcts.dat` is the original RADIAL text output. The CSV files are the convenient per-orbital data products.

## 7. Physical interpretation and important limitations

### Neutral potential versus a hole potential

The current calculation builds the DHFS density from the neutral ground-state occupations. The requested vacancy is only used as the final orbital in the transition selection. The electron is not removed from the target subshell before the potential is recalculated.

For a more advanced fluorescence calculation, one can implement a separate one-hole or relaxed-hole DHFS calculation and compare it with this neutral-orbital approximation. It should be an explicit model option, not an unnoticed change.

### Configuration assignment

`mendeleev` supplies a non-relativistic configuration. The Python code converts partial \(l\)-shell occupations by filling \(j=l-1/2\) before \(j=l+1/2\). This is simple and reproducible but can be inadequate for open-shell atoms. For careful work on transition metals, lanthanides, and actinides, compare with the actual ground-state jj occupations and consider explicit configuration input.

### Energy

The emitted photon energy is approximated by the difference of the two one-electron DHFS eigenvalues:

\[
\hbar\omega=E_i-E_f.
\]

This is not a total-energy difference between fully relaxed initial and final many-electron states. It omits relaxation and spectator-hole effects.

### Transition-rate validation

The program's E1 rate is an initial implementation. Before using it for quantitative yield work, independently validate:

- the reduced angular coefficient and its normalization;
- length-form versus velocity-form matrix elements;
- the degeneracy factors in \(A\) and \(f\);
- the relation between single-electron rate and total line rate for a partially occupied donor subshell;
- the numerical grid convergence;
- benchmark transition energies and rates.

The current program is useful for producing a consistent set of DHFS radial functions and for developing a separate Scofield-style integral implementation. It does not yet establish numerical agreement with Scofield (1969).

## 8. Suggested next steps

1. Validate the angular coefficient for a few analytically simple E1 channels.
2. Compare hydrogenic radial functions and transition rates at low \(Z\).
3. Check convergence with radial grid count and outer radius.
4. Verify the interpretation of donor occupancy and line strength against the desired observable.
5. Add explicit open-shell jj occupation handling or allow a user-supplied configuration.
6. Implement a separate vacancy-relaxed DHFS mode.
7. Add a separate Scofield-1969 model only after extracting his potential, exchange, normalization, phase, and transition-operator conventions from the paper.
