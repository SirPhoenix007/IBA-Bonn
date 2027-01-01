lazy import argparse
lazy import numpy as np
lazy import matplotlib.pyplot as plt
lazy import xraydb as xy
lazy import sympy as sp
lazy import pathlib
lazy import json
lazy import time
lazy import tqdm
lazy import csv
lazy import os
lazy import pandas as pd
lazy from functools import wraps
lazy from scipy import integrate
lazy from scipy.special import spherical_jn, factorial, gamma
lazy from sympy.physics.wigner import wigner_6j
lazy import mendeleev as md

from colors import load_colors
color_schemes = load_colors()

from matplotlib import rc
# rc('font',**{'family':'sans-serif','sans-serif':['Helvetica']})
## for Palatino and other serif fonts use:
plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times"],
    "text.usetex": True,
    "font.size": 8,
    "pgf.rcfonts": False,
    "figure.constrained_layout.use":True
})

plt.rcParams.update({
    "pgf.texsystem": "pdflatex",
    "pgf.preamble": "\n".join([
          r'\usepackage{amsmath}',
     ]),
})

def Todo():
    todos = ['1. create csv file with donor - vancancy - line_strength - A_coeff - photon E for a given vacancy/folder in relative terms to the larger alpha component (Kalpha2, Lalpha2,...)',
             '2. implement Scofield_1969 to calculate the transitions rates and transform them according to the paper into relative intensities',
             '3. plot all comparable value-subsets',
             '4. create a json file with those values to make them accessable to analysis',
             '5. analyse the Amersham spectra with these intensities',
             '6. create cheat sheet for Siegbahn to Orbital notation',
             '7. repeat for energy settings "calculated/xraylib/xraydb" and find their data sources',
             '8. calculate total radial electron density and compare with Lenz-Jensen theory']
    for t in todos:
        print(t)
    
    return 0


def kappa(l:int, j:float):
    #Dirac-Winkelimpulsquantenzahl
    
    if j - l == 1/2:
        k = -(l + 1)
    elif j -l == -1/2:
        k = l
    return k

def kappa_back(kappa:int):
    if kappa > 0:
        l = kappa
    elif kappa < 0:
        l = - kappa - 1
        
    j = np.abs(kappa) - 1/2
    
    return l,j

def read_dhfs_files(topdir:str):
    '''
    topdir: path to "work"
    '''
    file_data_base = {}
    file_path = pathlib.Path(topdir)
    for element in os.listdir(file_path/ "wavefunctions"):
        element_path = pathlib.Path(f"wavefunctions/{element}")
        print(element)
        for run in os.listdir(file_path/element_path):
            run_path = file_path / element_path / f"{run}"
            print(run_path)
            # With comparison.json file renew
            # cf = json.loads((run / "comparison.json").read_text())
            # file_data_base[run] = {'element':   element,
            #                        'vacancy':   cf['vacancy'],
            #                        'v_orbital': cf['vacancy_orbital'],
            #                        'orbitals':  cf['settings']['orbitals'],
            #                        'path':      element_path/f"{run}"}
    




def load_dhfs_data(workdir:str,
                   donor:str='2p3/2', vacancy:str='1s1/2',
                   setup:str='final-hole'):
    work = pathlib.Path(workdir)
    orbital_file = json.loads((work / "orbital_files.json").read_text())
    transition_file = json.loads((work / "transitions.json").read_text())
    
    line = next(t for t in orbital_file["transitions"] if t["from"] == donor and t["to"] == vacancy)
    transition = next(t for t in transition_file["transitions"] if t["from"] == donor and t["to"] == vacancy)
    
    photon_energy = transition['photon_energy_eV']
    line_strength = transition['line_strength_au']
    einstein_A    = transition['einstein_A_vacancy_s-1']
    
    files = line["setups"][setup]
    r, P_d, Q_d = np.loadtxt(work / files["donor_file"], delimiter=",", skiprows=1, unpack=True)
    r, P_v, Q_v = np.loadtxt(work / files["vacancy_file"], delimiter=",", skiprows=1, unpack=True)
    
    return {'donor':donor,
            'vacancy':vacancy,
            'photon_energy':photon_energy,
            'line_strength':line_strength,
            'einstein_A':einstein_A,
            'r_in_unit_a0':r,
            'P_d':P_d,
            'Q_d':Q_d,
            'P_v':P_v,
            'Q_v':Q_v}
    
    
def wf_plot(dhfs_dict:dict):
    
    DPI = 200
    
    fig, ax = plt.subplots(figsize=(8,4), dpi=DPI, nrows=2, sharex=True, height_ratios=[2,1])
    ax[0].plot(dhfs_dict['r_in_unit_a0'], (dhfs_dict['P_v']**2 + dhfs_dict['Q_v']**2), lw=0.7, color=color_schemes['c_nine'][0], label=f'{dhfs_dict['vacancy']}')
    ax[0].plot(dhfs_dict['r_in_unit_a0'], (dhfs_dict['P_d']**2 + dhfs_dict['Q_d']**2), lw=0.7, color=color_schemes['c_xray'][0], label=f'{dhfs_dict['donor']}')
    
    ax[1].plot(dhfs_dict['r_in_unit_a0'], dhfs_dict['P_v'], lw=0.7, ls='--', color=color_schemes['c_nine'][0], label=f'P_{dhfs_dict['vacancy']}')
    ax[1].plot(dhfs_dict['r_in_unit_a0'], 5*dhfs_dict['Q_v'], lw=0.7, ls='-.', color=color_schemes['c_nine'][0], label=f'Q_{dhfs_dict['vacancy']} x 5')
    ax[1].plot(dhfs_dict['r_in_unit_a0'], dhfs_dict['P_d'], lw=0.7, ls='--', color=color_schemes['c_xray'][0], label=f'P_{dhfs_dict['donor']}')
    ax[1].plot(dhfs_dict['r_in_unit_a0'], 5*dhfs_dict['Q_d'], lw=0.7, ls='-.', color=color_schemes['c_xray'][0], label=f'Q_{dhfs_dict['donor']} x 5')
    
    ax[1].set_xlabel(r'Radius r / $a_0$')
    ax[0].set_ylabel(r'Radial electron density / $a_0^{-1}$')
    ax[1].set_ylabel(r'Radial wf. components / $a_0^{-1/2}$')
    
    ax[0].xaxis.grid(True, which='major', linestyle='-', linewidth=0.6)
    ax[0].xaxis.grid(True, which='minor', linestyle=':', linewidth=0.4)
    ax[0].yaxis.grid(True, which='major', linestyle='-', linewidth=0.6)
    ax[0].yaxis.grid(True, which='minor', linestyle=':', linewidth=0.4)
    ax[1].xaxis.grid(True, which='major', linestyle='-', linewidth=0.6)
    ax[1].xaxis.grid(True, which='minor', linestyle=':', linewidth=0.4)
    ax[1].yaxis.grid(True, which='major', linestyle='-', linewidth=0.6)
    ax[1].yaxis.grid(True, which='minor', linestyle=':', linewidth=0.4)
    
    ax[0].set_xlim(1e-3,4e0)
    ax[0].set_xscale('log')
    ax[0].legend()
    ax[1].legend()
    plt.show()

#-------------SCOFIELD------------------------#

def scofield_Bab(k_a, k_b, l_a, j_a, l_b, j_b, L):
    first_term = ((2*l_a + 1)*(2*l_b + 1))/(L*(L+1))
    C_term = scofield_C2(l_a, l_b, L)
    W_term = scofield_W2(l_a, j_a, l_b, j_b, L)
    # print('B', L, first_term*C_term*W_term)
    return first_term*C_term*W_term

def scofield_C2(l_a, l_b, L):
    # print(l_a, l_b)
    J = L + l_a + l_b
    a1 = J - 2*L
    a2 = J - 2*l_a
    a3 = J - 2*l_b
    j1 = J/2 - L
    j2 = J/2 - l_a
    j3 = J/2 - l_b
    # print(a1, a2, a3, j1, j2, j3)
    first_term = ((2*L+1)*gamma(a1 + 1)*gamma(a2 + 1)*gamma(a3 + 1))/(gamma(J+2))
    second_term = (gamma(J/2 + 1))/(gamma(j1 + 1)*gamma(j2 + 1)*gamma(j3 + 1))
    # print('C', L, J, first_term * (second_term**2))
    return first_term * (second_term**2)

def scofield_W2(l_a, j_a, l_b, j_b, L):
    # 1 2 3
    # 4 5 6
    # a b e
    # d c f
    #a    b    c    d    e    f
    #1    2    5    4    3    6
    #j_a, l_a, j_b, l_b, 1/2, L
    W_value = wigner_6j(j_a, l_a, 0.5, l_b, j_b, L)
    # print('W', L, W_value**2)
    return W_value**2

def scofield_RLm(dhfs_dict:dict, k_a:float, k_b:float, L:int, omega:float, A:float):
    r = dhfs_dict['r_in_unit_a0']
    G_a = dhfs_dict['P_d']
    F_a = dhfs_dict['Q_d']
    G_b = dhfs_dict['P_v']
    F_b = dhfs_dict['Q_v']
    
    integral = integrate.simpson(spherical_jn(L, omega*r/A)*(F_b*G_a + F_a*G_b), x=r)
    # print('RLm:', L, (k_a + k_b) * integral)
    return (k_a + k_b) * integral

def scofield_RLe(dhfs_dict:dict, k_a:float, k_b:float, L:int, omega:float, A:float):
    r = dhfs_dict['r_in_unit_a0']
    G_a = dhfs_dict['P_d']
    F_a = dhfs_dict['Q_d']
    G_b = dhfs_dict['P_v']
    F_b = dhfs_dict['Q_v']
    
    first_term = integrate.simpson(spherical_jn(L-1, omega*r/A)*((k_b-k_a)*(F_b*G_a + F_a*G_b) + L*(F_b*G_a - F_a*G_b)) + spherical_jn(L, omega*r/A)*(L*(G_b*G_a + F_b*F_a)), x=r)
    # second_term = integrate.simpson(spherical_jn(L, omega*r)*(L*(G_b*G_a - F_b*F_a)), x=r)
    # print('RLe:', L, first_term)
    return first_term

def scofield_fLm(dhfs_dict:dict, omega:float, l_a:int, l_b:int, j_a:float, j_b:float, L:int, A:float):
    k_a = kappa(l_a, j_a)
    k_b = kappa(l_b, j_b)
    l_a, _ = kappa_back(kappa=-k_a)
    condition_1 = (L + l_a + l_b)%2 == 0
    condition_2 = np.abs(j_a - j_b) <= L
    condition_3 = L <= j_a + j_b
    if condition_1 == True and condition_2 == True and condition_3 == True:
        # print('-k_a', -k_a, 'k_b', k_b)
        B_term = scofield_Bab(-k_a, k_b, l_a, j_a, l_b, j_b, L)
        R_term = scofield_RLm(dhfs_dict, k_a, k_b, L, omega, A)
        result = float(omega**(-1)*B_term*R_term**2)
        return result
    else:
        return 0
    

def scofield_fLe(dhfs_dict:dict, omega:float, l_a:int, l_b:int, j_a:float, j_b:float, L:int, A:float):
    condition_1 = (L + l_a + l_b)%2 == 0
    condition_2 = np.abs(j_a - j_b) <= L
    condition_3 = L <= j_a + j_b
    if condition_1 == True and condition_2 == True and condition_3 == True:
        k_a = kappa(l_a, j_a)
        k_b = kappa(l_b, j_b)
        # print('k_a', k_a, 'k_b', k_b)
        B_term = scofield_Bab(k_a, k_b, l_a, j_a, l_b, j_b, L)
        R_term = scofield_RLe(dhfs_dict, k_a, k_b, L, omega, A)
        result = float(omega**(-1)*B_term*R_term**2)
        return result
    else:
        return 0

def scofield_Gamma_ab(dhfs_dict:dict, qmnumbers:dict):
    omega = dhfs_dict['photon_energy']/510998.95
    ALPHA = 1/(137.036)
    
    l_a, l_b = qmnumbers['l_d'], qmnumbers['l_v']
    j_a, j_b = qmnumbers['j_d'], qmnumbers['j_v']
    
    sum_term = 0
    for L in range(1, int(j_a+j_b)+1):
        sum_term += scofield_fLm(dhfs_dict, omega, l_a, l_b, j_a, j_b, L, ALPHA) +  scofield_fLe(dhfs_dict, omega, l_a, l_b, j_a, j_b, L, ALPHA)
        
    return (2*j_a + 1)*2*ALPHA*omega**2*sum_term*510998.95
    
def calculate_scofield(workdir:str,
                   donor:str='2p3/2', vacancy:str='1s1/2',
                   setup:str='final-hole', plot_bool:bool=False):
    
    ang_mom_qmn = {'s':0, 'p':1, 'd':2, 'f':3, 'g':4}
    qmnumbers = {'n_d':int(donor[0]), 'l_d':int(ang_mom_qmn[donor[1]]), 'j_d':float(int(donor[2])/2),
                 'n_v':int(vacancy[0]), 'l_v':int(ang_mom_qmn[vacancy[1]]), 'j_v':float(int(vacancy[2])/2)}
    
    dhfs_data = load_dhfs_data(workdir, donor, vacancy,setup)
    trans_rate = scofield_Gamma_ab(dhfs_data, qmnumbers)
    print(trans_rate)
    
    if plot_bool:
        wf_plot(dhfs_data)
    return trans_rate, dhfs_data

#-------------SCOFIELD------------------------#


if __name__ == "__main__":
    # # Todo()
    # workdir = "./RadiativeTransitionRates/atomic_dhfs_v3/work/wavefunctions/Fe/261227_201841"
    # # calculate_scofield(workdir, setup='final-hole')
    # Ka1, Ka1_data = calculate_scofield(workdir, donor='2p3/2', setup='final-hole')
    # Ka2, Ka2_data = calculate_scofield(workdir, donor='2p1/2', setup='final-hole')
    # kalpha = "K\u03B1"
    # kbeta = "K\u03B2"
    # print('='*20 + f'Fe {kbeta}/{kalpha}' + '='*20)
    # print('Transition Rate:'.ljust(20), Ka2/Ka1)
    # print('Scofield 1969:'.ljust(20), 0.1196/0.2341)
    # print('Line Strength:'.ljust(20), Ka2_data['line_strength']/Ka1_data['line_strength'])
    # print('Einstein A_coeff:'.ljust(20), Ka2_data['einstein_A']/Ka1_data['einstein_A'])
    # print('XrayDB:'.ljust(20), 0.29402/0.58028)
    # # calculate_scofield(workdir, donor='2p3/2', setup='frozen')
    # # print(0.2341)
    # print('='*48)
    # wf_plot(data)
    directory = "./RadiativeTransitionRates/atomic_dhfs_v3/work"
    read_dhfs_files(directory)