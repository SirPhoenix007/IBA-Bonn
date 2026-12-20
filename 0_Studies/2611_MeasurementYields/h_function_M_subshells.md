# Polarization function h_S(xi) for the M subshells

Source: Brandt & Lapicki, PRA 20, 465 (1979), Eqs. 15-16 (also Mukoyama 1991 Eq. 3.8, Liu & Cipolla 1996 Eq. A.4).

## Definition
zeta_S = 1 + (2 Z1 / (Z_2S theta_S)) [ g_S(xi) - h_S(xi) ]

h_S(xi; theta_S, c_S) = ( 2 n / (theta_S xi^3) ) * I( c_S n / xi )

Derivation check (1979, Eq. 15): eps^P = 1 - (Z1 w / v1^3) I(p_S w / v1).
With w = theta Z^2/(2 n^2) and v1 = xi theta Z/(2 n) (atomic units), Z1 w/v1^3 = 4 n Z1/(theta^2 Z xi^3)
= (2 Z1/(Z theta)) * 2n/(theta xi^3), and p_S w / v1 = c a w / v1 = c n / xi.  Verified.

## I(x), interpolation of the harmonic-oscillator polarization function (1979 paper, Mukoyama Sec. 3.1)
- 0 < x <= 0.035:     I = (3 pi/4) ( ln(1/x^2) - 1 )
- 0.035 < x <= 3.1:   I = exp(-2x) / ( 0.031 + 0.210 x^(1/2) + 0.005 x - 0.069 x^(3/2) + 0.324 x^2 )
- 3.1 < x <= 11:      I = 2 exp(-2x) / x^1.6
- x > 11:             I = 0
Note: Mukoyama prints the third branch without the factor 2; the factor 2 (1979 paper text, Liu's Eq. A.5) is the one
that makes I continuous at x = 3.1 (0.000644 vs 0.000664 with the 2; 0.000332 without).

## M-shell inputs
| Subshell | n | c_S = <r>/a_2S |
|---|---|---|
| M1 | 3 | 1.5 |
| M2, M3 | 3 | 25/18 = 1.3889 |
| M4, M5 | 3 | 21/18 = 1.1667 |
(theta_S is the target's reduced binding energy for that subshell; h scales as 1/theta_S.)

## Size of h (theta * h, i.e. h for theta = 1) next to g
| xi | 0.5 | 1 | 2 | 3 | 5 | 10 | 20 |
|---|---|---|---|---|---|---|---|
| M1 g | 0.851 | 0.766 | 0.523 | 0.328 | 0.149 | 0.042 | 0.011 |
| M1 theta*h | 0 | 0.0001 | 0.0047 | 0.0123 | 0.0181 | 0.0111 | 0.0034 |
| M2,3 g | 0.911 | 0.765 | 0.416 | 0.230 | 0.094 | 0.025 | 0.006 |
| M2,3 theta*h | 0 | 0.0003 | 0.0075 | 0.0173 | 0.0227 | 0.0126 | 0.0037 |
| M4,5 g | 0.973 | 0.733 | 0.310 | 0.155 | 0.060 | 0.015 | 0.004 |
| M4,5 theta*h | 0 | 0.0015 | 0.0197 | 0.0349 | 0.0360 | 0.0163 | 0.0042 |
(h/g is small up to xi ~ 2, comparable to g by xi ~ 5-10, where polarization takes over and zeta - 1 changes sign.)

## Code
```python
import numpy as np
def I(x, tail_factor=2.0):
    x = np.asarray(x, float); out = np.zeros_like(x)
    a = x <= 0.035; b = (x > 0.035) & (x <= 3.1); c = (x > 3.1) & (x <= 11)
    out[a] = 0.75*np.pi*(np.log(1/x[a]**2) - 1)
    xb = x[b]; out[b] = np.exp(-2*xb)/(0.031 + 0.210*xb**.5 + 0.005*xb - 0.069*xb**1.5 + 0.324*xb**2)
    xc = x[c]; out[c] = tail_factor*np.exp(-2*xc)/xc**1.6
    return out
def h(xi, theta, n, c):
    xi = np.asarray(xi, float)
    return 2*n/(theta*xi**3)*I(c*n/xi)
```

## Caveats
- The polarization function derives from a harmonic-oscillator model of the shell; it enters the shell only through n, c_S and theta_S, so extending it to M is a direct substitution, but nobody has validated it against M-shell data in these papers (Liu & Cipolla set no M-shell polarization at all).
- I(x) is quoted from the papers, not re-derived. Its stated accuracy is 1% for x < 3.1 and 5% for 3 < x < 11.
- Check against the 1981 paper's sample (K shell, xi = 0.222, c = 1.5): I(1.5/0.222) ~ 1e-7, so h ~ 0, as the paper says.
