## Reading the results

These notes describe the run made with the default settings (α = 1.5, 1200 points).

**What is verified numerically.** One-electron eigenvalues against the Dirac formula,
normalization, orthogonality, node counts, grid and radius convergence, and agreement
of the two retarded gauges. These test the implementation, not the physical model.

**Where the checks fail, and why the limits were not loosened.**

- *Fe and Cu Kα rates*: frozen orbitals sit about 4 % below Scofield and relaxed about
  4–5 % above. Part of the frozen deficit is the eigenvalue photon energy, about 41 eV
  low: with the tabulated energy it shrinks to about 2 %. Relaxation is therefore **not**
  uniformly an improvement. The relaxed model omits the non-orthogonality (overlap and
  exchange) terms of the many-electron amplitude.
- *Na D rates*: the ΔSCF photon energy is 0.1 eV (5 %) low. With the observed energy the
  calculated rate agrees with NIST to about 1 %.
- *Ne ionization energy*: 11 % low. A local Slater exchange is the likely cause;
  changing to α = 1.0 moves it by less than 0.1 eV and makes Na and the D lines worse.

**Energies.** ΔSCF is much closer than eigenvalue differences for Ar, Fe and Cu, but not
for Ag and Au, where it overshoots. Breit interaction, QED and finer nuclear effects are
absent and matter increasingly with Z; their size was not computed here, so agreement of
the frozen eigenvalue energy for heavy atoms should be read as partial cancellation.

**Comparability of the reference.** Scofield's Hartree-Fock treatment does not assume
identical initial- and final-state orbitals, unlike Hartree-Slater, so neither model here
is a like-for-like reproduction of it.
