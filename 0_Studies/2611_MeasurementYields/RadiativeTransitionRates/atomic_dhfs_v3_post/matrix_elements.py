"""Electric-dipole matrix elements between Dirac orbitals.

Convention: a = lower (vacancy) orbital, b = upper (donor) orbital,
omega = photon energy (a.u.), k = omega / c. Each function returns an
effective radial integral R (a0) so that the line strength is
S = (R * <kappa_a||C1||kappa_b>)**2.

Retarded forms: W. R. Johnson, Atomic Structure Theory, multipole matrix
elements in length (Babushkin) and velocity (Coulomb) gauge.
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import simpson
from scipy.special import spherical_jn
from sympy import Rational
from sympy.physics.wigner import wigner_3j

ALPHA_FS = 7.2973525693e-3
OPERATORS = ("length", "retarded-length", "retarded-velocity")


def reduced_c1(ja: float, jb: float) -> float:
    """<kappa_a || C^1 || kappa_b> for parity-allowed pairs."""
    if abs(ja - jb) > 1.0 + 1e-12:
        return 0.0
    value = wigner_3j(Rational(int(round(2 * ja)), 2), 1, Rational(int(round(2 * jb)), 2),
                      Rational(-1, 2), 0, Rational(1, 2))
    return float((-1) ** int(round(ja + 0.5)) * np.sqrt((2 * ja + 1) * (2 * jb + 1)) * value)


def radial_integral(a, b, omega: float, operator: str = "length") -> float:
    if a.r.shape != b.r.shape or not np.allclose(a.r, b.r, rtol=1e-6, atol=0):
        raise ValueError("Orbitals are on different radial grids.")
    r = a.r
    large_small = a.p * b.p + a.q * b.q
    if operator == "length":                      # non-retarded, long-wavelength
        return float(simpson(r * large_small, x=r))
    k = omega * ALPHA_FS
    x = k * r
    plus = a.p * b.q + a.q * b.p
    minus = a.p * b.q - a.q * b.p
    dk = (a.kappa - b.kappa) / 2.0
    j1_over_x = np.full_like(x, 1.0 / 3.0)
    np.divide(spherical_jn(1, x), x, out=j1_over_x, where=x > 1e-8)
    if operator == "retarded-length":
        f = spherical_jn(1, x) * large_small + spherical_jn(2, x) * (dk * plus + minus)
    elif operator == "retarded-velocity":
        f = -dk * (spherical_jn(1, x, derivative=True) + j1_over_x) * plus + j1_over_x * minus
    else:
        raise ValueError(f"Operator must be one of {OPERATORS}")
    return float(3.0 / k * simpson(f, x=r))


def overlap(a, b) -> float:
    return float(simpson(a.p * b.p + a.q * b.q, x=a.r))
