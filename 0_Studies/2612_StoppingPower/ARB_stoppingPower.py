# Ashley, Ritchie & Brandt Stopping Power
#by H. Schumacher

lazy import argparse
lazy import numpy as np
lazy import matplotlib.pyplot as plt
lazy import time
lazy import tqdm
lazy import math
lazy import mendeleev as md
lazy from functools import wraps
lazy from scipy import integrate
lazy import scipy.special as scsp

'''
SOURCES:
Ashley_1972.pdf -> (1)
Fernandez_Varea_2026.pdf -> (2)
Sannikov_1958.pdf -> (3)
Jensen_1932.pdf -> (4)
Lenz_1932.pdf -> (5)
Ashley_1973.pdf -> (6)
'''

#INDEX 1: PROJECTILE
#INDEX 2: TARGET

V_ZERO = 2.19*1e6
BOHR_RADIUS = 0.0529e-9
MYSTIC_CONSTANT = 0.8853
RYDBERG = 13.6 #eV
K_LJ = 7.583 #eV
K_B = 9.76 #eV
CHI_L = K_B/K_LJ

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
# ARB Correction Term
#########

def I_ARB(xi):
    '''
    Polarization function analytically derived by Fernandez-Varea et al. (2), describring what is needed in (1)
    and also in PSS correction of ECPSSR of Lapicki and Brandt.(Crazy, I know.)
    '''
    
    I1 = np.pi * (-xi*scsp.k1(2*xi) * (scsp.k0(xi)*scsp.i0(xi) + scsp.k1(xi)*scsp.i0(xi)) + 2*xi * scsp.k0(2*xi)*scsp.k1(xi)*scsp.i0(xi))
    I2 = np.pi * (2*xi*scsp.k1(2*xi) * scsp.k0(xi)*scsp.i0(xi) - scsp.k0(2*xi))
    return I1 + I2

def omega_0(r, chi, Z2, N2):
    '''
    That one fella from between eq. 11 and 12 in (1), how I hate him.
    '''
    
    c1, lam = lambda_calculation(Z2,N2)
    rLJ = rho_LJ(r, N, c1, lam)
    return chi * np.sqrt(rLJ*ELC**2/(EPS0*ME)), rLJ

def ARB_F_function(r, eta, chi, E1, Z1, Z2, N2):
    '''
    F-function from eq. 14 (1)
    '''
    #TODO w = eta*chi*Z2^(1/6)/x^.5 -> v1 implementation nach notizen.
    
    prefactor = 4*np.pi*BOHR_RADIUS / (V_ZERO * Z2**2)
    x, v1 = x_parameter(Z1, Z2, E1)
    integration = integrate.quad(lambda r: r**2 * omega_0(r, chi, Z2, N2)[0] * omega_0(r, chi, Z2, N2)[1] * I_ARB(xi=eta*r*omega_0(r, chi, Z2, N2)/v1))
    
    return prefactor * integration

#########
# Bethe-Bloch Term incl. stat. approx.
#########

def BB_L_function(r, chi, E1, Z1, Z2, N2):
    
    C = 1
    x, _ = x_parameter(Z1, Z2, E1)
    first_term = np.log(4*RYDBERG*x / CHI_L*K_LJ)
    
    c1, lam = lambda_calculation(Z2,N2)
    rLJ = rho_LJ(r, N, c1, lam)
    W0 = chi * np.sqrt(rLJ*ELC**2/(EPS0*ME))
    
    rho_c = (ME/(4*np.pi*chi**2*ELC**2))*(4*RYDBERG*x*Z2/(C*HBAR))
    rLJ_c, R = 0, 1e-3
    while rLJ_c < rho_c:
        rLJ_c = rho_LJ(R, N, c1, lam)
        R += 1e-4
    
    print(f'r_c = {R}')
 
    second_term = (4*np.pi)/Z2 * integrate.quad(lambda r: r**2 * rho_LJ(r, N, c1, lam) * np.log(4*RYDBERG*x / (HBAR*chi * np.sqrt(rho_LJ(r, N, c1, lam)*ELC**2/(EPS0*ME)))/Z2), 0, R)
    
    return first_term - second_term

if __name__ == "__main__":
    #Test K+ Jensen Values
    Z = 37
    N = 37
    c1, L = lambda_calculation(Z,N)
    s = np.linspace(1e-6, 40, 400001) # s = x = sqrt(r/lambda)
    r = L * s**2
    total_Q = integrate.quad(lambda r: 4 * np.pi * r**2 * rho_LJ(r, N, c1, L), s[0], s[-1])
    print(total_Q)
    plt.plot(r, 4*np.pi*r**2*rho_LJ(r, N, c1, L)) #x-axis: r in a_0, y-axis in electrons/a_0
    plt.xlim(-0.1,6)
    plt.show()
