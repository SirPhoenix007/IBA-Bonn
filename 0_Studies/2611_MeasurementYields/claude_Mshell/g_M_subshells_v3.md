# g(xi) for the M subshells: impact-parameter weights W_S derived from Bang & Hansteen (1959)

Supersedes the weights in g_M_subshells_v2.md for the p and d subshells (M2,3 and M4,5). M1 is unchanged.

## 1. What Bang & Hansteen 1959 (Mat.Fys.Medd. 31, no. 13) contains
- K shell only. Straight-line impact-parameter amplitude, Eq. 3.3: dsigma/dE = 4 pi Z1^2 (M1 e^4/E1 hbar^2) Int p dp |M_p|^2,
  M_p = <f| e^{i q0 z} K0(q0 rho) |i>.
- Eq. 3.10 (the key integral): Int_0^inf t^(m+1) J_m(pt) (t^2+q0^2)^(-mu-1) dt = p^mu q0^(m-mu) 2^(-mu)/Gamma(mu+1) * K_(m-mu)(p q0).
- Eq. 3.11-3.12 (slow collisions, 1s): M_p(0,0) ~ (alpha/2) N_i N_f q0^-4 (p q0)^2 K_2(p q0), so
  (dsigma/dE)_p  proportional to  (p q0)^4 K_2^2(p q0).   <- this is W_K(x) = x^4 K_2^2(x), x = p q0.
  Total (Eq. 3.13): proportional to q0^-10 (the "q^-10" law Brandt & Lapicki quote).
- p. 11: "higher l-values ... exhibit a similar dependence on p" (via Eq. 3.10). The paper does not work out p or d states.
- Hansteen & Mosebekk (the L-shell work cited by Brandt & Lapicki) is a different, later publication; the 1959 paper has no Mosebekk.

## 2. Deriving W for any initial l (my extension, not in the paper)
At slow collisions (q0 >> alpha, k -> 0) the form factor F(q) = <f|e^{iq.r}|i> at large q comes from the Coulomb cusp:
 psi_i psi_f* ~ r^(l+1) Y_lm  =>  F ~ q^-(l+4) Y_lm(q_hat)  (final state ~ s wave).
Then, per m,  A_lm(p) = Int d^2q_perp e^{i q_perp.p} F(q)/q^2  with q^2 = q_perp^2 + q0^2, which by Eq. 3.10 gives Bessel K's.
Weight: W_l(x) proportional to sum_m |A_lm|^2 (x = p q0). Numerical Hankel transforms give:
- l = 0:  x^4 K_2^2                          (exact; = Bang & Hansteen Eq. 3.12, and = Brandt & Lapicki Eq. 16 for K, L1)
- l = 1:  x^6 [ K_2^2 + K_3^2 ]               (m = +-1 gives K_2^2, m = 0 gives K_3^2; agrees to 4e-5)
- l = 2:  x^8 [ 1.05 K_2^2 + 6.46 K_3^2 + K_4^2 ]   (numerical, ~0.3% accurate)
Each is normalised to Int W x dx = 1.

## 3. Check against the 1979 L2,3 polynomial (xi = impact velocity parameter, spherical 2p, cutoff c = 1.25)
| xi | W = x^6 K_3^2 only (1974 Eq. 16 as printed) | W = x^6(K_2^2+K_3^2) (derived) | 1979 polynomial |
|---|---|---|---|
| 0.222 | 0.9914 | 0.9902 | 0.9924 |
| 0.5 | 0.9148 | 0.9030 | 0.8995 |
| 1 | 0.5843 | 0.5479 | 0.5492 |
| 2 | 0.2187 | 0.1943 | 0.1942 |
| 5 | 0.0403 | 0.0348 | 0.0348 |
The derived weight reproduces the published L2,3 g to 0.2% for xi >= 1, whereas the K_3^2-only weight is off by 7-16%.
So the earlier unexplained L2,3 mismatch is explained: the 1979 function must have been computed with the two-term weight.
(The 1974 text gives W_L2,3 = (7/1152) x^6 K_3^2 on p. 476; I could not make that match the 1979 polynomial.)
Caution: I did not check the 1974 equation against a second copy, so the K_3^2-only form may be a misprint or my misreading.

## 4. M-shell g (cutoff c = <r>/a: M1 1.5, M2,3 25/18, M4,5 21/18; n = 3 hydrogenic U_nl as in v1/v2)
| xi | 0.05 | 0.1 | 0.222 | 0.5 | 1 | 2 | 5 | 10 |
|---|---|---|---|---|---|---|---|---|
| M1 (3s) | 0.9860 | 0.9620 | 0.9131 | 0.8512 | 0.7663 | 0.5225 | 0.1489 | 0.0420 |
| M2,3 (3p), derived W | see below | 0.9977 | 0.9789 | 0.9043 | 0.7460 | 0.3837 | 0.0820 | 0.0214 |
| M2,3, old K_3^2-only W | 0.9998 | 0.9980 | 0.9812 | 0.9114 | 0.7648 | 0.4161 | 0.0939 | 0.0249 |
| M4,5 (3d), derived W | 1.0000 | 1.0000 | 0.9982 | 0.9557 | 0.6162 | 0.2036 | 0.0337 | 0.0084 |
| M4,5, old K_4^2-only W | 1.0000 | 1.0000 | 0.9989 | 0.9733 | 0.7330 | 0.3095 | 0.0597 | 0.0154 |
(M2,3 at xi = 0.05 is 0.9998 with either weight.) The change is up to 17% (M2,3) and 40% (M4,5) at xi >= 1; at xi < 0.3 it is below 0.5%.

## 5. Rational fits g = (1 + N xi + C(N,2) xi^2 + a3 xi^3 + ... + a_{N-2} xi^{N-2}) / (1+xi)^N, fit range xi = 0.02-30
- M1: unchanged (N = 9): 1, 9, 27.429, 87.019, 55.711, 172.337, 37.43, 4.39 (0.95%).
- M2,M3: N = 10: 1, 10, 45, 125.13, 87.583, 419.295, 43.894, 26.453, 2.055 (max error 0.56%).
- M4,M5: no compact fit is good. N = 11 gives 1.2% (1, 11, 55, 133.534, 468.715, 536.708, -46.13, 87.535, 5.959, 0.918) with a negative coefficient;
  N = 12 gives 0.45%. For M4,5 I'd rather use the direct integral (Section 6) or interpolate the table.
These polynomials are fits: large-xi limits are not enforced exactly here (the exact asymptotes are 2.314/xi^2 for M2,3 and 0.993/xi^2 for M4,5).

## 6. Computing g directly
g_S(xi) = n^2 Int_0^{c n/xi} U_nl(n xi x) W_l(x) x dx, with U_nl from v1 and W_l above (normalised numerically).

## Caveats
- The p and d weights rest on my cusp argument (final state ~ s wave, only the leading non-analytic term). The s case is exact and the p case reproduces the published 1979 L2,3 values, but the d weight (and the 1.05/6.46 coefficients) has no external check.
- j-dependence (M2 vs M3, M4 vs M5) is still not separated.
- The polarization function h from h_function_M_subshells.md is independent of W and unchanged.
