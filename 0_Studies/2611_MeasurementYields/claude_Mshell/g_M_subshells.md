# g(ξ) for the M subshells, following Brandt & Lapicki (1974), Eqs. 13–20

## Procedure (as in the paper, generalized from n=2 to n=3)
1. Binding increase (Eq. 13/14): the projectile at distance R raises the electron binding energy by the first-order energy <Z1 e²/|R−r|>.
   With y = Z_2M·R (a.u.) and hydrogenic density ρ_nl:
   ε_S(y) = 1 + (2 n² Z1 /(θ_S Z_2M)) · U_nl(y),   U_nl(y) = (1/y)∫0^y P dr + ∫y^∞ P/r dr,  P = r²R_nl².
   For n=2 this gives the paper's U = [1 − e^{-y}(1 + 3y/4 + y²/4 + c y³/72)]/y with c = 9 (2s) [reproduced exactly].
2. Impact-parameter average (Eqs. 15–16): y = nξx, weight W_l(x) = N_l x^{2l+4} K_{l+2}²(x), ∫W x dx = 1
   (s: x⁴K₂², p: x⁶K₃² — the paper's L1 and L2,3 forms; d: x⁸K₄²).
3. ε_S = 1 + (2Z1/θ_S Z_2S) g_S(ξ),   g_S(ξ) = n² ∫0^∞ U_nl(nξx) W_l(x) x dx,   g(0)=1, g → n<1/x>/ξ for large ξ.
4. Fit to the paper's form g = (1 + 9ξ + a2ξ² + … + a8ξ⁸)/(1+ξ)⁹, with a8 = n<1/x>_W exact (large ξ),
   a2 = 36 + g2 exact (small ξ), remaining coefficients least-squares fitted (relative error).

## Exact hydrogenic potential functions, n = 3 (y = Z_2M R)
y·U = 1 − e^{-2y/3}·[1 + 5y/9 + 4y²/27 + 4y³/81 − 4y⁴/729 + 4y⁵/2187]   (3s)
y·U = 1 − e^{-2y/3}·[1 + 5y/9 + 4y²/27 + 2y³/81 + 2y⁴/729 + 2y⁵/2187]   (3p)
y·U = 1 − e^{-2y/3}·[1 + 5y/9 + 4y²/27 + 2y³/81 + 2y⁴/729 + 2y⁵/10935]  (3d)

## Results: g_{M_i}(ξ) = (1 + 9ξ + a2ξ² + a3ξ³ + a4ξ⁴ + a5ξ⁵ + a6ξ⁶ + a7ξ⁷ + a8ξ⁸)/(1+ξ)⁹

| Subshell | a2 | a3 | a4 | a5 | a6 | a7 | a8 (exact) | max rel. fit error |
|---|---|---|---|---|---|---|---|---|
| M1 (3s) | 27.43 | 83.9 | 90.33 | 97.46 | 64.47 | 21.4 | 2.846 | 1.4e-6 |
| M2, M3 (3p) | 36.0 | 82.3 | 89.36 | 115.8 | 58.34 | 18.25 | 2.283 | 5e-4 |
| M4, M5 (3d) | 36.0 | 83.54 | 129.87 | 112.07 | 57.05 | 16.14 | 1.956 | 1e-4 |

(fit range ξ = 0.02–10)

## Validation and caveat
- Same code for n=2, s state: g_L1 agrees with the paper's Eq. 18 to ~0.1% (e.g. ξ=1: 0.7230 vs 0.7217).
- The paper's L2 and L3 differ (c ≈ 7 and ≈ 4; my fit of Eq. 19/20 gives 6.8 and 3.8), whereas a spherical hydrogenic 2p
  density gives c = 3 for both. The text does not say how the L-S-coupled states give different c, and I could not derive
  it from the stated physics. So M2≠M3 and M4≠M5 cannot be separated here: the table gives the spherical (j-averaged)
  result for each l. If you have the anisotropy prescription behind c(L2), c(L3), it plugs into step 1 directly.
