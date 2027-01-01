# Ashley, Ritchie & Brandt Stopping Power
#by H. Schumacher

lazy import argparse
lazy import numpy as np
lazy import matplotlib.pyplot as plt
lazy import time
lazy import tqdm
lazy import math
lazy import json
lazy import pathlib
lazy import mendeleev as md
lazy from functools import wraps, lru_cache
lazy from scipy import integrate
lazy from scipy import optimize
lazy import scipy.special as scsp

'''
SOURCES:
Ashley_1972.pdf -> (1)
Fernandez_Varea_2026.pdf -> (2)
Sannikov_1958.pdf -> (3)
Jensen_1932.pdf -> (4)
Lenz_1932.pdf -> (5)
Ashley_1973.pdf -> (6)
Lindhard_1964.pdf -> (7)
Rousseau_1970.pdf -> (8)
Ziegler_1974.pdf -> (9)
'''

#INDEX 1: PROJECTILE
#INDEX 2: TARGET

V_ZERO = 2.19*1e6
BOHR_RADIUS = 0.0529e-9
MYSTIC_CONSTANT = 0.8853 #Thomas-Fermi constant
RYDBERG = 13.6 #eV
K_LJ = 7.583 #eV

def k_B(Z2):
    return 9.76*(1 + 6.02*(Z2**(-1.19)))

def x_parameter(Z1:int, Z2:int, E1:float):
    '''
    Index 1: Projectile\n
    Z1, E1 in MeV\n
    \n
    Index 2: Target\n
    Z2\n
    \n
    Conversion from (1)\n
    v_1^2/v_0^2 = 40.2*E1 in MeV/amu
    '''
    
    M1 = md.element(Z1).atomic_weight
    x = float((40.2*E1/M1)/Z2)
    v1 = float(np.sqrt(40.2*E1/M1 * V_ZERO**2))
    
    return x, v1

#########
# Rho Lenz-Jensen
#########
A_0 = 0.52918 #Angström per a_0
kappa = 0.6 * (3*np.pi / (8*np.sqrt(2))) ** (2/3) #Jensen (1a)
ELC = 1.602E-19
ME = 9.109E-31
EPS0 = 8.854E-12
HBAR = 1.054572E-34

def P0(c1):
    '''
    Mystery factor stemming from Jensen. Sannikov has P0 = 4P leading to the weird 10.2.
    '''
    
    return 2.0 * sum(math.comb(3,k) * math.factorial(k + 2) * c1**k for k in range(4))

def lambda_LJ(Z,T):
    '''
    Scaling.
    '''
    
    return 1.0 / (Z**(1/3) * T)

def Jensen_Energy_Integrals(c):
    '''
    To calculate lambda and it's inverse, one needs these coefficients P1-P3. They require some major ass integration. See (4).
    '''
    
    P_0 = P0(c)
    f = lambda s: np.exp(-s)*(1+c*s)**3 / (4*np.pi*P_0*s**3) # density function
    P_1, _ = integrate.quad(lambda s: 4*np.pi*s**2 * f(s) * 2*s, 0, 80) #(7a)
    
    Q = lambda s: integrate.quad(lambda t: 4*np.pi*t**4 * f(t) * 2*t, 0, s)[0]
    out = lambda s: integrate.quad(lambda t: 4*np.pi*t**2 * f(t) * 2*t, s, 80)[0]
    
    P_2 = 0.5*integrate.quad(lambda s: 4*np.pi*s**4 * f(s) * (Q(s)/s**2 + out(s))*2*s, 1e-9, 60, limit=200)[0] #(7b)
    P_3 = kappa*(4*np.pi)**(2/3) * integrate.quad(lambda s: f(s)**(5/3)*4*np.pi*s**4*2*s, 1e-9, 80, limit=200)[0] #(7c)
    
    return P_1, P_2, P_3

def F12(c, Z, N):
    '''
    This is also part of the lambda calculation of (4).
    '''
    
    P_1, P_2, P_3 = Jensen_Energy_Integrals(c)
    return (N/Z)*P_1 - (N/Z)**2*P_2, (N/Z)**(5/3)*P_3 #(7d)
   
def lambda_calculation(Z, N):
    '''
    Plot twist. Actually lambda is not calculated but is a result of delE/dellambda = 0.
    '''
    
    cgrid = np.linspace(0.10, 0.40, 151)
    best_c1 = max(cgrid, key=lambda c: (lambda F: F[0]**2 / F[1])(F12(c, Z, N)))
    F1, F2 = F12(best_c1, Z, N)
    return best_c1, 1.0/(Z**(1/3) * 0.5 * F1/F2) #c1, lambda in a_0
    
def rho_LJ(r, N, c1, lambda_value):
    '''
    Magically, here now, it appears, the radial electron density by Lenz (5) and Jensen (4).
    '''
    
    x = np.sqrt(r/lambda_value)
    return N/(4 * np.pi * lambda_value**3 * P0(c1)) * np.exp(-x) * (1 + c1*x)**3 / x**3

#########
# DHFS Wavefunction Radial Electron Density
#########
#TODO IMPLEMENT QM RHO FROM FILE

#########
# ARB Correction Term
#########
E_H = 2*RYDBERG          # Hartree in eV
A0_M = 5.29177e-11       # m
U_ME = 1822.888          # electron masses per u
N_A = 6.02214e23

lambda_calculation = lru_cache(maxsize=None)(lambda_calculation)


def I_ARB(xi):
    '''
    Polarization function analytically derived by Fernandez-Varea et al. (2), describring what is needed in (1)
    and also in PSS correction of ECPSSR of Lapicki and Brandt.(Crazy, I know.)
    (claude) -> using exponentially scaled versions to cope with overflow
    '''
    k0, k1, i0, i1 = scsp.k0e(xi), scsp.k1e(xi), scsp.i0e(xi), scsp.i1e(xi)
    K0, K1 = scsp.k0e(2*xi), scsp.k1e(2*xi)

    return np.pi*np.exp(-2*xi)*(xi*K1*(k0*i0 - k1*i1) + K0*(2*xi*k1*i0 - 1))

def omega_0(rho, chi):
    '''
    That one fella from between eq. 11 and 12 in (1), how I hate him.
    '''
    return chi*np.sqrt(4*np.pi*rho)
    # c1, lam = lambda_calculation(Z2,N2)
    # rLJ = rho_LJ(r, N, c1, lam)
    # return chi * np.sqrt(4*np.pi*rLJ), rLJ

def radial_integral(g, Z2, s_max=200):
    '''
    eq.14 in (1) with g(rho, r) being handed to this function.
    4*pi * int r^2 rho g(rho, r) dr, with r = lambda*s^2
    '''
    c1, lam = lambda_calculation(Z2, Z2)
    def f(s):
        r = lam*s*s
        rho = rho_LJ(r, Z2, c1, lam)
        return 4*np.pi*r*r*rho*g(rho, r) * 2*lam*s
    return integrate.quad(f, 0, s_max, limit=200)[0]

def ARB_F_function(v1, Z2, eta, chi):      # eq. 14
    def g(rho, r):
        w0 = omega_0(rho, chi)
        return w0*I_ARB(eta*r*w0/v1)
    return radial_integral(g, Z2) / Z2**2


#########
# Bethe-Bloch Term incl. stat. approx.
#########
def BB_L_function(v1, Z2, chi, C=1.0):     # eq. 13
    c1, lam = lambda_calculation(Z2, Z2)
    two_v2 = 2*v1**2                             # = 4*Ry*x*Z2 in Hartree
    s_c = optimize.brentq(lambda s: omega_0(rho_LJ(lam*s*s, Z2, c1, lam), chi) - two_v2/C, 1e-6, 60)
    shell = radial_integral(lambda rho, r: np.log(two_v2/omega_0(rho, chi)), Z2, s_c) / Z2
    return np.log(two_v2/(Z2*chi*K_LJ/E_H)) - shell

#########
# Stopping Power Calculation
#########


def stopping_power(E_MeV, Z1, M1, Z2, M2, density, eta):   # eq. 12
    '''
    E_MeV: total kinetic energy;
    M in u; density in g/cm^3;
    returns keV/um
    '''
    v1 = np.sqrt(2*E_MeV*1e6/E_H / (M1*U_ME))
    x = v1**2/Z2
    
    n2 = density*1e6*N_A/M2 * A0_M**3            # atoms per a0^3
    
    chi_L = k_B(Z2)/K_LJ
    ETA_0 = eta
    if Z2 < 13:
        eta_F = ETA_0*(1.23 + 0.717*Z2**(-1))
    if Z2 >= 13:
        eta_F = ETA_0*(0.8/1.29)*(1 + 6.02*Z2**(-1.19))
    L = BB_L_function(v1, Z2, chi=chi_L) + Z1/np.sqrt(Z2)*ARB_F_function(v1, Z2, eta_F, chi=1.3)/x**1.5
    S_au = 4*np.pi*Z1**2*n2*Z2/v1**2 * L         # Hartree per a0
    return S_au*E_H/A0_M * 1e-9

def check_alpha_in_Si(E0=1.0, d_um=1.0, Z2=14):
    ETA_0 = 2.5
    if Z2 < 13:
        eta_F = ETA_0*(1.23 + 0.717*Z2**(-1))
    if Z2 >= 13:
        eta_F = ETA_0*(0.8/1.29)*(1 + 6.02*Z2**(-1.19))
    S = lambda E: stopping_power(E, 2, 4.001506, 14, 28.085, 2.329, ETA_0)
    sol = integrate.solve_ivp(lambda z, E: [-S(E[0])*1e-3], (0, d_um), [E0], rtol=1e-6) #initial value problem
    E_out = sol.y[0, -1]
    print(f"{eta_F}: S({E0} MeV) = {S(E0):.0f} keV/um = {S(E0)*10/2.329:.1f} MeV cm^2/g, "
          f"E_out = {E_out:.3f} MeV, loss = {(E0-E_out)*1e3:.0f} keV")

#TODO QM radial electron wavefunction implementation (rerun ARB) -> also plot difference between rho_LJ and rho_qm
#TODO Ziegler, Rousseau, Lindhard/Winther implementation for low-energy particles
#TODO try to produce the Ziegler polynomial coefficients (compare Claude session "ARB stopping power code review")
#TODO produce a plot for two or three elements showcasing the results with errors comparing to NIST data (each for protons and alphas, but start with alphas)
#TODO effective charge of the moving ion?

if __name__ == "__main__":
    # #Test K+ Jensen Values
    # Z = 37
    # N = 37
    # c1, L = lambda_calculation(Z,N)
    # s = np.linspace(1e-6, 40, 400001) # s = x = sqrt(r/lambda)
    # r = L * s**2
    # total_Q = integrate.quad(lambda r: 4 * np.pi * r**2 * rho_LJ(r, N, c1, L), s[0], s[-1])
    # print(total_Q)
    # plt.plot(r, 4*np.pi*r**2*rho_LJ(r, N, c1, L)) #x-axis: r in a_0, y-axis in electrons/a_0
    # plt.xlim(-0.1,6)
    # plt.show()
    check_alpha_in_Si(E0=30.0)
    # print(602.3/579.7)