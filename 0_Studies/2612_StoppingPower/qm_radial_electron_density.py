#Implementation of calculation of RED from DHFS wavefunctions
#by H. Schumacher

lazy import argparse
lazy import numpy as np
lazy import matplotlib.pyplot as plt
lazy import time
lazy import tqdm
lazy import math
lazy import json
lazy import os
lazy import pathlib
lazy import mendeleev as md
lazy from functools import wraps, lru_cache
lazy from scipy import integrate
lazy from scipy import optimize
lazy import scipy.special as scsp

def load_dhfs_wf(workdir:str, element:str, run:str):
    wf_dict = {}
    work_dir = pathlib.Path(workdir)
    wf_dir = (work_dir / f"wavefunctions/{element}/{run}/states/reference/wavefunctions")
    cf_file = json.loads((work_dir / f"wavefunctions/{element}/{run}/comparison.json").read_text())
    occupation_numbers = cf_file['models']['frozen']['reference_configuration']
    for file in wf_dir.iterdir():
        if file.suffix == '.csv':
            orbital_name = file.stem.split('_')[1] + '/2'
            r, P, Q = np.loadtxt(file, delimiter=',', skiprows=1, unpack=True)
            wf_dict[file.stem] = {'r':r, 'P':P, 'Q':Q, 'N':occupation_numbers[orbital_name]}
    
    return wf_dict   

def plot_wfs(wf_dict:dict): 
    plt.figure()
    elec_dens = np.zeros(shape=1200) #rho
    rad_elec_dens = 0 # 4*pi*r²*rho
    charge_number = np.zeros(shape=1200)
    for k in list(wf_dict.keys()):
        orbital_wf = wf_dict[k]['P']**2 + wf_dict[k]['Q']**2
        weighted_orbital = wf_dict[k]['N']*integrate.simpson(wf_dict[k]['P']**2 + wf_dict[k]['Q']**2, x=wf_dict[k]['r'])
        charge_number += weighted_orbital
        elec_dens += wf_dict[k]['N']*orbital_wf
        plt.plot(wf_dict[k]['r'], orbital_wf)
    rad_elec_dens = 4 * np.pi * wf_dict[list(wf_dict.keys())[0]]['r']**2 * elec_dens
    print('Ne=', round(charge_number[-1]))
    plt.plot(wf_dict[k]['r'], elec_dens, label=r'$\rho$')
    plt.plot(wf_dict[k]['r'], rad_elec_dens, label=r'$4\cdot\pi r^2\cdot\rho$') #WHY ARE YOU SO LARGE?
    plt.xlim(0,8)
    plt.legend()
    plt.show()

workdir = '../2611_MeasurementYields/RadiativeTransitionRates/atomic_dhfs_v3_pre/work'
element = 'Si'
run     = '270101_230947'

wf_dict = load_dhfs_wf(workdir, element, run)
plot_wfs(wf_dict)