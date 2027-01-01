# Validation report

44 of 55 checks within limits. Regenerate with `python validation/validate.py`. The limits are working tolerances chosen for this model, not accuracy guarantees.

## 1. One-electron limit (point nucleus)

Eigenvalues against the exact Dirac formula (1s, 2s, 2p, 3s, 3d5/2):

| Z | E(1s) DHFS (Eh) | E(1s) exact (Eh) | worst rel. error | < 1e-6 |
|---|---|---|---|---|
| 1 | -0.500007 | -0.500007 | 3.2e-08 | pass |
| 26 | -341.097840 | -341.097837 | 8.1e-09 | pass |
| 79 | -3434.586800 | -3434.586775 | 7.3e-09 | pass |

2p3/2 → 1s rate (s⁻¹) and gauge agreement:

| Z | length (non-retarded) | retarded length | retarded velocity | vel/len − 1 | < 1e-6 |
|---|---|---|---|---|---|
| 1 | 6.26838e+08 | 6.26824e+08 | 6.26824e+08 | -1.8e-08 | pass |
| 26 | 2.88587e+14 | 2.84039e+14 | 2.84039e+14 | 3.2e-08 | pass |
| 79 | 2.61328e+16 | 2.22777e+16 | 2.22777e+16 | -1.4e-08 | pass |

Hydrogen with the reduced-mass factor: 6.2648e+08 s⁻¹ (reference 6.2649e+08): pass.

## 2. Normalization, orthogonality, gauge invariance

Node counts (n − l − 1) are enforced for every orbital at run time.

| Atom | orbitals | max |norm−1| (<1e-5) | max same-κ overlap (<1e-5) | max gauge diff., K lines, frozen (<1e-4) |
|---|---|---|---|---|
| Ar | 7 | 8.2e-08 pass | 8.2e-09 pass | 8.0e-08 pass |
| Fe | 10 | 6.9e-08 pass | 1.7e-08 pass | 1.3e-07 pass |
| Au | 22 | 9.6e-08 pass | 2.7e-08 pass | 9.2e-08 pass |

## 3. Grid convergence (K–L3, relaxed orbitals, ΔSCF energy)

**Fe**

| points | rmax | E(1s) Eh | E(2p3/2) Eh | Kα1 ΔSCF eV | A s⁻¹ |
|---|---|---|---|---|---|
| 600 | 75 | -260.316660 | -26.484517 | 6412.524 | 3.890754e+14 |
| 1200 | 75 | -260.316650 | -26.484511 | 6412.524 | 3.890755e+14 |
| 2400 | 75 | -260.316660 | -26.484513 | 6412.524 | 3.890756e+14 |
| 4800 | 75 | -260.316660 | -26.484512 | 6412.524 | 3.890756e+14 |
| 2400 | 150 | -260.316660 | -26.484513 | 6412.524 | 3.890756e+14 |

Default grid (1200) against 4800 points (limits: eigenvalues 1e-5 rel., energy 0.2 eV, rate 1e-4 rel.): eigenvalues pass, energy pass, rate pass, rmax pass.

**Au**

| points | rmax | E(1s) Eh | E(2p3/2) Eh | Kα1 ΔSCF eV | A s⁻¹ |
|---|---|---|---|---|---|
| 600 | 75 | -2975.309000 | -438.120870 | 69203.535 | 3.801963e+16 |
| 1200 | 75 | -2975.309000 | -438.120870 | 69203.535 | 3.801964e+16 |
| 2400 | 75 | -2975.309000 | -438.120860 | 69203.535 | 3.801964e+16 |
| 4800 | 75 | -2975.309000 | -438.120860 | 69203.535 | 3.801964e+16 |
| 2400 | 150 | -2975.309000 | -438.120870 | 69203.535 | 3.801965e+16 |

Default grid (1200) against 4800 points (limits: eigenvalues 1e-5 rel., energy 0.2 eV, rate 1e-4 rel.): eigenvalues pass, energy pass, rate pass, rmax pass.

## 4. Published K-shell data

Rates: J. H. Scofield, Phys. Rev. A 9, 1041 (1974), Table I, as distributed in fisx 1.3.2 (fisx_data/KShellRates.dat); entries between tabulated Z may be interpolated there.  
Energies: xraylib 4.3.0 LineEnergy (tabulated experimental/evaluated line energies).

Photon energy, calculated minus tabulated (eV). Frozen uses eigenvalue differences; relaxed uses ΔSCF. Breit and QED are in neither.

| Atom | Line | tabulated eV | frozen | relaxed ΔSCF |
|---|---|---|---|---|
| Ar | KL2 | 2955.3 | -27.1 | +3.4 |
| Ar | KL3 | 2957.4 | -26.8 | +3.5 |
| Ar | KM2 | 3190.1 | -27.1 | +4.0 |
| Ar | KM3 | 3190.2 | -27.0 | +4.1 |
| Fe | KL2 | 6390.9 | -40.9 | +9.1 |
| Fe | KL3 | 6403.9 | -41.0 | +8.6 |
| Fe | KM2 | 7058.0 | -42.5 | +6.4 |
| Fe | KM3 | 7058.0 | -40.9 | +8.0 |
| Cu | KL2 | 8027.9 | -43.1 | +14.0 |
| Cu | KL3 | 8047.8 | -41.8 | +14.6 |
| Cu | KM2 | 8905.3 | -42.4 | +10.7 |
| Cu | KM3 | 8905.3 | -39.7 | +13.3 |
| Ag | KL2 | 21990.3 | -28.9 | +68.7 |
| Ag | KL3 | 22162.9 | -23.1 | +71.3 |
| Ag | KM2 | 24911.6 | -22.2 | +73.0 |
| Ag | KM3 | 24942.6 | -21.3 | +73.7 |
| Au | KL2 | 66991.3 | +193.6 | +377.4 |
| Au | KL3 | 68806.2 | +234.2 | +397.3 |
| Au | KM2 | 77577.1 | +239.9 | +414.4 |
| Au | KM3 | 77981.9 | +246.3 | +418.9 |

Rate per K vacancy, deviation from Scofield (%). The first column is the non-retarded operator of the original code (frozen orbitals), here with the occupancy factor added so it is comparable.

| Atom | Line | Scofield s⁻¹ | frozen, non-retarded | frozen, retarded | relaxed, retarded | frozen at tabulated E | relaxed at tabulated E |
|---|---|---|---|---|---|---|---|
| Ar | KL2 | 3.616e+13 | -6.6 | -6.5 | +7.6 | -3.9 | +7.3 |
| Ar | KL3 | 7.171e+13 | -6.1 | -6.8 | +7.3 | -4.2 | +7.0 |
| Ar | KM2 | 3.707e+12 | -25.5 | -25.3 | -4.5 | -23.4 | -4.8 |
| Ar | KM3 | 7.293e+12 | -24.5 | -25.0 | -3.7 | -23.0 | -4.1 |
| Fe | KL2 | 1.896e+14 | -4.6 | -4.2 | +4.7 | -2.3 | +4.2 |
| Fe | KL3 | 3.713e+14 | -2.7 | -4.2 | +4.8 | -2.3 | +4.4 |
| Fe | KM2 | 2.537e+13 | -14.3 | -13.8 | -6.3 | -12.2 | -6.6 |
| Fe | KM3 | 4.999e+13 | -12.7 | -14.0 | -6.3 | -12.5 | -6.6 |
| Cu | KL2 | 3.064e+14 | -4.2 | -3.7 | +4.1 | -2.1 | +3.5 |
| Cu | KL3 | 5.971e+14 | -1.8 | -3.6 | +4.2 | -2.1 | +3.7 |
| Cu | KM2 | 4.086e+13 | -13.1 | -12.5 | -7.1 | -11.2 | -7.4 |
| Cu | KM3 | 8.007e+13 | -10.9 | -12.6 | -6.9 | -11.4 | -7.4 |
| Ag | KL2 | 2.429e+15 | -3.2 | -1.7 | +2.7 | -1.3 | +1.8 |
| Ag | KL3 | 4.588e+15 | +3.1 | -2.0 | +2.6 | -1.7 | +1.6 |
| Ag | KM2 | 4.237e+14 | -9.5 | -7.4 | -4.6 | -7.1 | -5.5 |
| Ag | KM3 | 8.249e+14 | -2.8 | -7.6 | -4.4 | -7.4 | -5.2 |
| Au | KL2 | 2.200e+16 | -6.0 | -0.9 | +1.6 | -1.7 | -0.1 |
| Au | KL3 | 3.743e+16 | +15.4 | -1.2 | +1.6 | -2.2 | -0.2 |
| Au | KM2 | 4.254e+15 | -11.8 | -4.0 | -3.3 | -4.9 | -4.8 |
| Au | KM3 | 8.219e+15 | +11.7 | -4.3 | -2.5 | -5.2 | -4.1 |

The last two columns replace the calculated photon energy by the tabulated one (ω³ rescaling), which separates energy error from matrix-element error. They are diagnostics, not model results.

Limits applied to Kα lines for Z ≥ 26: rates within 3 %, relaxed energies within 1 %. The other rows are reported without a limit.

## 5. Neutral, ionized and excited configurations (ΔSCF)

First ionization energies:

| Atom | ΔSCF eV | reference eV | diff % | < 10 % |
|---|---|---|---|---|
| Li | 5.129 | 5.392 | -4.9 | pass |
| Ne | 19.216 | 21.565 | -10.9 | **FAIL** |
| Na | 4.658 | 5.139 | -9.4 | pass |
| Ar | 14.373 | 15.760 | -8.8 | pass |

Sodium D lines, separate SCF for each state. NIST Handbook of Basic Atomic Spectroscopic Data, https://physics.nist.gov/PhysRefData/Handbook/Tables/sodiumtable3_a.htm. The NIST vacuum/air wavelength difference (0.03 %) is ignored here.

| Line | ΔSCF eV | observed eV | A calc. | A NIST | diff % | < 10 % | diff % at observed E |
|---|---|---|---|---|---|---|---|
| 3p1/2 → 3s | 2.0014 | 2.1029 | 5.349e+07 | 6.140e+07 | -12.9 | **FAIL** | +1.1 |
| 3p3/2 → 3s | 2.0033 | 2.1050 | 5.364e+07 | 6.160e+07 | -12.9 | **FAIL** | +1.0 |

## 6. Neutral vs vacancy-relaxed orbitals

**Fe K**

| Line | ΔE eV | A neutral | A relaxed | ΔA % | ΔS % | initial-hole ΔA % | final-hole ΔA % | spectator overlap² |
|---|---|---|---|---|---|---|---|---|
| 2p1/2 → 1s1/2 | +50.1 | 1.8166e+14 | 1.9851e+14 | +9.28 | +6.73 | +4.70 | +4.51 | 0.990 |
| 2p3/2 → 1s1/2 | +49.6 | 3.5582e+14 | 3.8908e+14 | +9.34 | +6.83 | +4.73 | +4.51 | 0.990 |
| 3p1/2 → 1s1/2 | +48.9 | 2.1877e+13 | 2.3764e+13 | +8.62 | +6.38 | +5.31 | +5.10 | 0.945 |
| 3p3/2 → 1s1/2 | +48.8 | 4.3006e+13 | 4.6846e+13 | +8.93 | +6.69 | +5.54 | +5.15 | 0.945 |

**Au K**

| Line | ΔE eV | A neutral | A relaxed | ΔA % | ΔS % | initial-hole ΔA % | final-hole ΔA % | spectator overlap² |
|---|---|---|---|---|---|---|---|---|
| 2p1/2 → 1s1/2 | +183.8 | 2.1812e+16 | 2.2361e+16 | +2.52 | +1.68 | +1.09 | +1.30 | 0.998 |
| 2p3/2 → 1s1/2 | +163.1 | 3.6999e+16 | 3.8020e+16 | +2.76 | +2.03 | +1.20 | +1.30 | 0.997 |
| 3p1/2 → 1s1/2 | +174.4 | 4.0837e+15 | 4.1140e+15 | +0.74 | +0.07 | -0.09 | +1.29 | 0.986 |
| 3p3/2 → 1s1/2 | +172.5 | 7.8686e+15 | 8.0115e+15 | +1.82 | +1.15 | +0.75 | +1.30 | 0.985 |
| 4p1/2 → 1s1/2 | +180.1 | 9.5781e+14 | 9.6629e+14 | +0.89 | +0.21 | +0.20 | +1.43 | 0.968 |
| 4p3/2 → 1s1/2 | +179.6 | 1.8632e+15 | 1.9044e+15 | +2.21 | +1.53 | +1.25 | +1.47 | 0.965 |
| 5p1/2 → 1s1/2 | +197.6 | 1.6933e+14 | 1.7596e+14 | +3.91 | +3.15 | +3.24 | +2.79 | 0.932 |
| 5p3/2 → 1s1/2 | +196.8 | 3.1589e+14 | 3.3417e+14 | +5.79 | +5.02 | +4.82 | +2.98 | 0.927 |

*spectator overlap²* is a diagonal estimate of the factor that the non-relaxing electrons would contribute. It is **not** applied to any rate.

## 7. Occupation prescriptions for an open shell (Al, K–M)

| mode | 3p1/2 → 1s (s⁻¹) | 3p3/2 → 1s (s⁻¹) |
|---|---|---|
| average | 4.270e+10 | 8.487e+10 |
| jj-lowest | 1.281e+11 | absent |

Aluminium has one 3p electron. Filling low j first removes the 3p3/2 line altogether; the statistical average gives both with a ratio near 2:1.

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
