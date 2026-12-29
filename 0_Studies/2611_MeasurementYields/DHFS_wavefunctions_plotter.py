lazy import argparse
lazy import numpy as np
lazy import matplotlib.pyplot as plt
lazy import xraydb as xy
lazy import time
lazy import tqdm
lazy import csv
lazy import os
lazy import pandas as pd
lazy from functools import wraps
lazy from scipy import integrate
lazy from scipy.special import expn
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

parser = argparse.ArgumentParser(description='DHFS Wavefunction Plotting')


def collect_wavefunctions(elem:str):
    path = './RadiativeTransitionRates/atomic_dhfs_v1/work/wavefunctions/'
    full_wf_dict = {}
    for file in os.listdir(path):
        if file.split('_')[0] == elem:
            key = file.split('_')[1] + '_2'
            full_wf_dict[key] = pd.read_csv(path + file, header=0, delimiter=',')
    return full_wf_dict, list(full_wf_dict.keys())

def wf_plotter_selected(wf_dict:dict, orbitals:list, component_wise:bool=False):
    DPI = 250
    plt.figure(figsize=(6,4), dpi=DPI)
    for orb in orbitals:
        df = wf_dict[orb]
        r_a0 = np.array(df.iloc[:,0].tolist())
        P_component = np.array(df.iloc[:,1].tolist())
        Q_component = np.array(df.iloc[:,2].tolist())
        plt.plot(r_a0, (P_component**2 + Q_component**2), lw=0.7, label=f'{orb}')
        if component_wise:
            plt.plot(r_a0, P_component, ls=':', lw=0.5, label=f'P_{orb}')
            plt.plot(r_a0, Q_component, ls='-.', lw=0.5, label=f'Q_{orb}')
    
    plt.xscale('log')
    plt.xlim(1e-3,1e1)
    plt.legend(ncols=2)
    plt.show()
    return 0

if __name__ == "__main__":
    # args = parser.parse_args()
    Au_wf_dict, all_orbitals = collect_wavefunctions(elem='Au')
    orbitals = ['1s1_2', '2p1_2', '2p3_2']
    wf_plotter_selected(Au_wf_dict, orbitals, component_wise=True)