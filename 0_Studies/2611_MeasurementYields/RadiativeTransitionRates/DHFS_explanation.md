# How the RADIAL DHFS atomic calculation works

## 1. Purpose and scope

The bundled `radial/DHFS/DHFS.f` program performs a self-consistent, central-field **Dirac–Hartree–Fock–Slater (DHFS)** calculation for an atom or positive ion. It obtains a spherically averaged electronic potential and solves the radial Dirac equation for each occupied relativistic subshell.

The implementation bundled here is RADIAL version 2018. Its own source header states that the quantities are in Hartree atomic units unless specified otherwise:

- length: Bohr radius, \(a_0\);
- energy: Hartree, \(E_h\);
- \(\hbar=m_e=e=1\);
- \(1 E_h \simeq 27.211386\ \mathrm{eV}\).

The Python driver supplies a **neutral-atom ground-state configuration**. It does not remove the requested vacancy when constructing the DHFS potential. Consequently, this is a neutral-atom orbital model used to evaluate a transition into a designated hole, not a self-consistent one-hole calculation.

## 2. What the name means

- **Dirac:** relativistic one-electron orbitals are calculated from the radial Dirac equation, including large and small components and spin–orbit structure.
- **Hartree:** the direct electrostatic interaction of each electron with the spherically averaged charge density of all electrons is included.
- **Fock–Slater:** the nonlocal exchange interaction is approximated by a local, density-dependent exchange potential. This is not a full nonlocal Hartree–Fock exchange calculation.
- **Self-consistent:** the potential is built from the orbitals, while the orbitals are solved in that potential. The two are iterated until the potential and density are mutually consistent.

The calculation is central-field and subshell-averaged. It does not resolve a complete many-electron atomic state or all multiplet/configuration-interaction effects.

## 3. Relativistic subshell labels

Each occupied shell is described by:

- principal quantum number \(n\);
- orbital angular momentum \(l\);
- total angular momentum \(j\), supplied to the Fortran program as `2j`;
- occupation \(q\).

For \(l>0\), the two relativistic subshells are

\[
j=l-\frac12,\qquad j=l+\frac12,
\]

with capacities \(2j+1=2l\) and \(2l+2\), respectively. For an \(s\) shell, \(l=0\) and \(j=1/2\).

The DHFS program stores the relativistic quantum number \(\kappa\), which is related to \(l,j\) by

\[
\kappa =
\begin{cases}
-(l+1), & j=l+\frac12,\\
+l, & j=l-\frac12.
\end{cases}
\]

The sign of \(\kappa\) distinguishes the two spin–orbit partners. The Python configuration conversion uses a low-\(j\)-first filling prescription for partially occupied \(l>0\) shells. This is a practical spherical jj assignment; it is not a full open-shell term calculation.

## 4. Radial Dirac orbitals

For a central potential \(V(r)\), the Dirac spinor is separated into angular spinors and two radial functions. RADIAL denotes the radial components by \(P(r)\) and \(Q(r)\). In the convention used by the package, a bound orbital is normalized as

\[
\int_0^\infty \left[P_{n\kappa}(r)^2+Q_{n\kappa}(r)^2\right]\,dr=1.
\]

`P` is the large radial component and `Q` is the small radial component. They are radial functions, not the full three-dimensional wavefunction; the angular spinor and radial \(1/r\) factor are part of the separation convention.

The DHFS code calls RADIAL's `DBOUND` routine to solve the bound-state radial Dirac equation for each occupied \((n,\kappa)\). The numerical solver uses a power-series method and spline representation of the potential. The RADIAL source describes the central potential through the tabulated quantity \(rV(r)\), and uses a natural cubic spline to interpolate that quantity.

The DHFS code additionally renormalizes each computed orbital on its working grid. This reduces accumulated numerical normalization error during the self-consistent iteration.

## 5. Electron density from the orbitals

For a spherical central-field atom, the radial probability density contributed by a subshell is proportional to

\[
q_{n\kappa}\left(P_{n\kappa}(r)^2+Q_{n\kappa}(r)^2\right),
\]

where \(q_{n\kappa}\) is the occupation. In the source, `RDEN` is the radial electron density, \(4\pi r^2\rho(r)\). The total density is assembled by summing the occupied subshell contributions:

\[
RDEN(r)=\sum_{n\kappa}q_{n\kappa}
\left(P_{n\kappa}(r)^2+Q_{n\kappa}(r)^2\right).
\]

Thus the density used to build the potential is not an independent input: it follows from the current set of orbitals and their occupations.

## 6. The potential

The total central potential is composed of three terms:

\[
V(r)=V_{\rm nuc}(r)+V_{\rm el}(r)+V_{\rm x}(r).
\]

The Fortran program stores and iterates on \(rV(r)\), rather than \(V(r)\) itself.

### 6.1 Nuclear potential

The input `C4` is the atomic weight used to determine the nuclear size model. If a positive atomic weight is supplied, the code uses a finite Fermi nuclear charge distribution. If the weight is zero, it uses a point nucleus. The Python driver supplies the element's `mendeleev` atomic weight, so its normal path selects the finite-size nuclear model.

The DHFS source constructs the Fermi distribution using an average-radius parameter proportional to \(A^{1/3}\) and a fixed skin-thickness parameter, normalizes it to total charge \(Z\), and calculates the corresponding electrostatic nuclear potential. This is an approximate nuclear charge model, not an isotope-specific measured charge distribution.

### 6.2 Direct electronic (Hartree) potential

The electron density generates the classical electrostatic potential of the spherical electron cloud. The source evaluates the spherical Coulomb contribution by radial integrations, using the density both inside and outside the observation radius. The result is the direct Hartree screening of the nuclear field.

In physical terms, the nuclear attraction is partially screened by the repulsion from all the other electrons.

### 6.3 Local exchange potential

The source uses a local Slater-type exchange potential. In terms of the volume density \(\rho(r)\), its standard form is

\[
V_{\rm x}(r)=-\alpha\left(\frac{3\rho(r)}{\pi}\right)^{1/3}.
\]

The input parameter `alpha` selects the exchange convention used by this implementation:

- \(\alpha=1.5\): Slater exchange (the default in this project);
- \(\alpha=1.0\): the Kohn–Sham option identified by the RADIAL source.

This is a local exchange approximation. It should not be described as exact Hartree–Fock exchange.

For a one-electron atom/shell special case, the source sets the exchange term to cancel the self-interaction contribution in the direct potential.

### 6.4 Latter tail correction

The source applies a Latter-type correction to the outer potential. For an atom or ion with nuclear charge \(Z\) and electron count \(N_e\), the asymptotic potential has the residual ionic Coulomb tail

\[
V(r)\longrightarrow -\frac{Z-N_e+1}{r}.
\]

Equivalently, \(rV(r)\) tends to \(-Z+N_e-1\). This gives the correct long-range charge seen by an electron outside the atom/ion in this central-field model.

## 7. Radial grid and initial guess

The main program reads the number of grid points and outer radius. The supplied Python defaults are:

- `nr = 1200` radial points;
- `rmax = 75` Bohr radii.

The Fortran program enforces its own grid limits and constructs a nonuniform radial grid using `SGRID`. The grid is dense near the nucleus, where the wavefunctions and potential vary rapidly, and extends to the specified outer region. For positive outer radius, the program uses asymptotic boundary conditions and enforces a minimum outer radius of 75 Bohr radii.

The initial electron density is a normalized Thomas–Fermi–Molière-type analytic approximation. It is only a starting guess. The self-consistent density is subsequently replaced by the density generated from the calculated orbitals.

## 8. Self-consistency loop

The central procedure is the Fortran subroutine `DHFS(ALPHA,IWR)`. Its main steps are:

1. Build an initial potential from the starting density (`SFIELD`).
2. Mix the old potential and newly calculated potential.
3. Interpolate the current \(rV(r)\) on the radial grid.
4. For every occupied subshell, solve the bound Dirac equation using `DBOUND` (or `DBNDWS` for Wigner–Seitz boundary conditions).
5. Normalize each radial orbital.
6. Rebuild the total electron density by summing occupation-weighted \(P^2+Q^2\).
7. Recalculate the direct and exchange potential from that density (`SFIELD`).
8. Measure the relative change in the potential.
9. Adjust the potential-mixing weight and repeat until the convergence criterion is met.

The source allows up to 300 iterations. It uses a mixing factor to stabilize the feedback between density and potential. The code reports a convergence indicator called `CHI`, based on the largest relative difference between the current potential and the newly generated potential. If it does not converge within its iteration limit, the Fortran program stops with a non-convergence message.

After convergence, the code updates the potential and recalculates the orbitals and density for the final output. It sorts shell records by energy for reporting, but the radial functions are associated with their shell records.

## 9. Additional energy and integral calculations

After the self-consistent orbitals have been obtained, the main program calls `EXPVAL`. This routine calculates quantities such as:

- shell kinetic energies;
- nuclear interaction contributions;
- shell-pair electrostatic interaction integrals;
- total binding energy;
- shell ionization-energy estimates.

The source comments that its total binding energy and ionization energies are exact for closed-shell configurations within the model's stated energy expression. Open-shell results should be treated with the appropriate caution.

The `SLATER` function evaluates radial Slater integrals. It solves associated radial differential equations by a power-series method rather than directly performing a naive two-dimensional double integral. These integrals are used in the average electrostatic interaction-energy calculation.

## 10. Files produced by the DHFS program

The exact set depends on options, but the Python workflow particularly uses:

- `dhfs.dat`: readable summary of the atom, model, energies, and potential information;
- `rwavefcts.dat`: radial wavefunctions for the occupied shells;
- `dhfs_stdout.txt`: captured standard output and error from the executable;
- `DHFS.in`: the input deck generated by Python.

The Python code reads `rwavefcts.dat` and extracts, for each shell, the eigenvalue and tabulated radius, \(P(r)\), and \(Q(r)\).

## 11. What DHFS does not include

This implementation is a central-field independent-particle model with local exchange. It does not, by itself, include:

- a self-consistent potential with the specified vacancy removed;
- a fully nonlocal Hartree–Fock exchange operator;
- configuration interaction or detailed atomic multiplet structure;
- explicit electron correlation beyond the adopted mean-field model;
- radiative/QED corrections such as self-energy and vacuum polarization;
- isotope-specific measured nuclear charge distributions;
- post-transition relaxation and spectator-hole effects.

The current Python program uses the neutral ground-state density even when it calculates a transition into a K, L, or M vacancy. This choice should be kept explicit when comparing to experiment or to Scofield's 1969 calculations.

## 12. Interpretation for a radiative transition

For a transition \(a\to b\), the program exports the bound orbitals for both subshells from the same neutral-atom DHFS calculation. Each orbital CSV contains:

- `r_a0`: radial coordinate in Bohr radii;
- `P_large_a0^(-1/2)`: large radial component;
- `Q_small_a0^(-1/2)`: small radial component.

The associated `manifest.json` records the orbital label, \(n,l,2j\), occupation, eigenvalue in Hartree, number of radial points, and numerical norm.

These are the one-electron radial ingredients for a separate transition-integral calculation. The transition operator, angular factors, photon-energy prescription, and emission-rate formula are not supplied by the DHFS orbital solver itself.

## 13. Source-level guide to the Fortran implementation

The following routines are particularly relevant in the supplied `DHFS.f`:

| Routine | Role |
|---|---|
| Main program | Reads atom/configuration/model input, builds grid and starting density, calls DHFS and EXPVAL, writes output |
| `DHFS` | Self-consistent iteration over potential, orbitals, and density |
| `SFIELD` | Builds the screened potential from nuclear, direct-electron, and exchange terms; applies tail correction |
| `EXPVAL` | Calculates energy expectation values and shell interaction-energy contributions |
| `SLATER` | Evaluates radial Slater integrals used by `EXPVAL` |
| `SORTSH` | Sorts shell records by increasing energy for output/final processing |
| `GNURWF` | Generates a gnuplot script for potential and radial-wavefunction plots |
| `CPROF` | Calculates momentum-space radial functions and Compton profiles when that optional feature is requested |
| `ELEMNT` | Supplies tabulated element/configuration data when the Fortran program is asked to generate its own ground-state configuration |

The radial bound-state integration itself is delegated to the RADIAL package, notably `DBOUND`.

## 14. Practical convergence and validation advice

For quantitative work, vary the numerical grid and outer radius and check stability of:

- orbital eigenvalues;
- the norm \(\int(P^2+Q^2)\,dr\);
- the radial transition integral;
- the resulting radiative rate.

A good norm is necessary but does not prove that the radial shape or transition rate is converged. Compare at least a few elements/transitions with independent published data and, for low \(Z\), hydrogenic limits where applicable.

For a later Scofield reproduction, the exact potential construction, exchange convention, nuclear model, radial-function phase convention, and transition operator must be checked against the 1969 paper. Matching only the DHFS label is not sufficient.
