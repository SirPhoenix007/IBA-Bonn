# M4,M5 g(xi) fit (N = 12) and what xi means in SI units

Companion to g_M_subshells_v3.md (weights, derivation, other fits) and h_function_M_subshells.md.

## 1. M4,M5 (3d) fit, N = 12

g(xi) = (1 + 12 xi + 66 xi^2 + 252.25 xi^3 + 87.954 xi^4 + 2258.971 xi^5 - 707.529 xi^6 + 531.119 xi^7 + 7.458 xi^8 + 12.921 xi^9 + 0.785 xi^10) / (1 + xi)^12

Fitted over xi = 0.02-30 to the direct integral (derived W, cutoff c = 21/18, n = 3 hydrogenic 3d potential).
Keep all three decimals: rounding to one decimal gives ~1% errors at xi = 20-30.

| xi | direct integral | N = 12 fit | rel. error |
|---|---|---|---|
| 0.02 | 1.0000 | 1.0002 | +0.02% |
| 0.1 | 0.99996 | 1.0015 | +0.15% |
| 0.5 | 0.9557 | 0.9578 | +0.22% |
| 1 | 0.6162 | 0.6160 | -0.03% |
| 2 | 0.2036 | 0.2033 | -0.17% |
| 5 | 3.365e-2 | 3.372e-2 | +0.20% |
| 10 | 8.408e-3 | 8.395e-3 | -0.15% |
| 20 | 2.101e-3 | 2.105e-3 | +0.20% |
| 30 | 9.337e-4 | 9.318e-4 | -0.21% |
| 60 (outside fit) | 2.334e-4 | 2.289e-4 | -1.9% |
| 100 (outside fit) | 8.403e-5 | 8.124e-5 | -3.3% |

Tail: the fit's last coefficient is 0.785; the exact large-xi limit is g -> 0.993/xi^2. So the fit is only reliable for xi <~ 30.
The numerator has a negative coefficient (-707.5) with large cancelling terms; this is a fit artefact, not an error, but it makes the result sensitive to coefficient rounding.

Other subshells, for reference (from g_M_subshells_v2/v3, same form g = (1 + N xi + C(N,2) xi^2 + ...)/(1+xi)^N):
- M1: N = 9: 1, 9, 27.429, 87.019, 55.711, 172.337, 37.43, 4.39 (0.95%)
- M2,M3: N = 10: 1, 10, 45, 125.13, 87.583, 419.295, 43.894, 26.453, 2.055 (0.56%)

## 2. Direct values of g (derived weights)

| xi | 0.05 | 0.1 | 0.222 | 0.5 | 1 | 2 | 5 | 10 |
|---|---|---|---|---|---|---|---|---|
| M1 (3s) | 0.9860 | 0.9620 | 0.9131 | 0.8512 | 0.7663 | 0.5225 | 0.1489 | 0.0420 |
| M2,3 (3p) | 0.9998 | 0.9977 | 0.9789 | 0.9043 | 0.7460 | 0.3837 | 0.0820 | 0.0214 |
| M4,5 (3d) | 1.0000 | 1.0000 | 0.9982 | 0.9557 | 0.6162 | 0.2036 | 0.0337 | 0.0084 |

## 3. Converting xi to velocity and energy

xi = 2 v1 / (theta v_2s), with v_2s = Z_2s v0 / n.  So  v1 = xi * theta * Z_2s * v0 / (2n).
- v0 = 2.188e6 m/s (atomic unit of velocity); 1 v0 corresponds to 24.80 keV per nucleon.
- M4,5 (n = 3): Z_2s = Z2 - 21.15;  theta = n^2 E_b / (Z_2s^2 * 13.606 eV).
- M5 binding energies used (approximate, from memory, not checked against a table): Mo 227 eV, Ag 368.3 eV, Au 2206.5 eV, Pb 2484 eV.
  Replace by the real value for your target; the formula is the same.
- E per nucleon (relativistic) = 931.494 MeV * (gamma - 1); 1 MeV = 1.602e-13 J.

Projectile speed v1 in 10^6 m/s (fraction of c):

| xi | Mo (theta 0.345) | Ag (0.365) | Au (0.436) | Pb (0.444) |
|---|---|---|---|---|
| 0.3 | 0.79 (0.003) | 1.03 (0.003) | 2.76 (0.009) | 2.95 (0.010) |
| 1 | 2.63 (0.009) | 3.44 (0.011) | 9.20 (0.031) | 9.85 (0.033) |
| 5 | 13.1 (0.044) | 17.2 (0.057) | 46.0 (0.153) | 49.2 (0.164) |
| 10 | 26.3 (0.088) | 34.4 (0.115) | 92.0 (0.307) | 98.5 (0.328) |
| 30 | 78.8 (0.263) | 103 (0.344) | 276 (0.921) | 295 (0.985) |

Projectile energy per nucleon, MeV/u (relativistic kinematics):

| xi | Mo | Ag | Au | Pb |
|---|---|---|---|---|
| 1 | 0.036 | 0.061 | 0.44 | 0.50 |
| 5 | 0.90 | 1.5 | 11 | 13 |
| 10 | 3.6 | 6.2 | 47 | 55 |
| 30 | 34 | 60 | 1450 | 4510 |

In joules per nucleon: multiply by 1.602e-13 (e.g. Ag at xi = 30: 9.7e-12 J).

Validity: Brandt & Lapicki (1979) limit the theory to kinetic energy per mass below 50 MeV/u. That is xi ~ 10 for Au and Pb and xi ~ 30 for Ag.
For Au and Pb at xi = 30 the projectile is at 0.92c and 0.99c and the nonrelativistic definition of xi no longer applies.

## 4. Specific projectiles on the M4,5 shells (xi values)

| Projectile | v1 | Mo | Ag | Au | Pb |
|---|---|---|---|---|---|
| alpha, 5.6 MeV (1.40 MeV/u) | 1.64e7 m/s (0.055c) | 6.3 | 4.8 | 1.8 | 1.7 |
| proton, 2 MeV | 1.95e7 m/s (0.065c) | 7.4 | 5.7 | 2.1 | 2.0 |
| proton, 8 MeV | 3.89e7 m/s (0.130c) | 14.8 | 11.3 | 4.2 | 4.0 |

xi depends only on velocity, so a 5.6 MeV alpha has the same xi as a 1.4 MeV proton. The binding correction (eps - 1 = 2 Z1 g / (theta Z_2s)) does scale with Z1, so it doubles for alphas.
All of these lie inside the N = 12 fit range (xi <= 30).
