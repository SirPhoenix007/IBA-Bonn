# g(xi) for M subshells, with the Brandt-Lapicki 1979 (PRA 20, 465) cutoff

## Definition (1979 paper, Eq. 18)
g_S(xi; c) = n^2 * Int_0^{c n/xi} U_nl(n xi x) W_l(x) x dx
- U_nl: spherical hydrogenic potential average (exact forms below), y = n xi x
- W_l(x) = N_l x^(2l+4) K_(l+2)^2(x), normalised so Int_0^inf W x dx = 1
- cutoff impact parameter p_S = <r>_S, so c_S = <r>/a_2S = (3n^2 - l(l+1)) / (2 n^2)
  (gives 1.5, 1.5, 1.25 for K, L1, L2,3, exactly the paper's values)
- p > p_S collisions polarise the shell instead: that is the h_S term, not part of g

c values: M1 = 1.5, M2,M3 = 25/18 = 1.3889, M4,M5 = 21/18 = 1.1667

## Check on K and L (my numerical g vs 1979 polynomial, Eq. 19)
| xi | K mine/1979 | L1 mine/1979 | L2,3 mine/1979 |
|---|---|---|---|
| 0.222 | 0.9211 / 0.9284 | 0.9089 / 0.9038 | 0.9914 / 0.9924 |
| 1 | 0.3512 / 0.3530 | 0.6580 / 0.6542 | 0.5843 / 0.5492 |
| 5 | 0.0202 / 0.0203 | 0.0731 / 0.0735 | 0.0403 / 0.0348 |
Paper's own sample value g_K(0.222) = 0.922 (1981 paper, App. B): matches mine (0.9211) better than the polynomial.
K and L1 reproduced to ~0.5%. L2,3 is only reproduced for xi <~ 0.5; it differs by 7-16% at xi >= 1.

## M-shell results: g = (1 + N xi + a2 xi^2 + ... + a_{N-2} xi^{N-2}) / (1+xi)^N
Constraints: a1 = N; a2 = C(N,2) + g2 (small-xi); a_{N-2} = exact large-xi asymptote (g -> a_{N-2}/xi^2); rest fitted.
| Subshell | N | coefficients a0..a_{N-2} | max fit error |
|---|---|---|---|
| M1 (3s) | 9 | 1, 9, 27.429, 87.019, 55.711, 172.337, 37.43, 4.39 | 0.95% |
| M2, M3 (3p) | 10 | 1, 10, 45, 124.704, 103.048, 380.95, 86.702, 26.336, 2.541 | 0.61% |
| M4, M5 (3d) | 11 | 1, 11, 55, 162.156, 288.308, 747.7, 110.799, 100.529, 16.506, 1.551 | 0.61% |
(fit range xi = 0.02-60; the powers 9/10/11 follow the K,L1 / L2,3 pattern; they are a choice)

Direct numerical values:
| xi | 0.05 | 0.1 | 0.222 | 0.5 | 1 | 2 | 5 | 10 |
|---|---|---|---|---|---|---|---|---|
| M1 | 0.9860 | 0.9620 | 0.9131 | 0.8512 | 0.7663 | 0.5225 | 0.1489 | 0.0420 |
| M2,3 | 0.9998 | 0.9980 | 0.9812 | 0.9114 | 0.7648 | 0.4161 | 0.0939 | 0.0249 |
| M4,5 | 1.0000 | 1.0000 | 0.9989 | 0.9733 | 0.7330 | 0.3095 | 0.0597 | 0.0154 |

(all values include the cutoff; for xi <~ 0.5 they coincide with the uncut 1974-type values because the cutoff then lies far in the tail of W.)

## Caveats
- M2/M3 and M4/M5 are not separated (spherical j-averaged density), as in the 1979 L2,3 function.
- The polarisation term h_S (Eq. 16, with I(x) and c_S above) is not included; it is needed for zeta_S = 1 + (2Z1/(Z2S theta))(g - h).
- Exact potential functions U_nl for n=3 are in the earlier file g_M_subshells.md.
