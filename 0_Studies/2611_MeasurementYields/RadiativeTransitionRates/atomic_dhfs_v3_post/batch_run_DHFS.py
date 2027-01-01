import atomic_transitions_batch as at
import mendeleev as md
import numpy as np
import pathlib

if __name__ == "__main__":
    atoms = np.arange(92,119,1)
    shells = ['K', 'L1', 'L2', 'L3', 'M1', 'M2', 'M3', 'M4', 'M5']
    workdir = pathlib.Path('E:/DHFS')
    orbitals_fh = False
    energy_source = ''
    for symbol in atoms:
        for vacancy in shells:
            try:
                if orbitals_fh:
                    result = at.run(symbol, vacancy, orbitals='final-hole', verbose=True, compare_setups=False)
                else:
                    result = at.run(symbol, vacancy, verbose=True, compare_setups=True, workdir=workdir)
            except (ValueError, RuntimeError) as exc:
                print('[batch-run dhfs]', f"{symbol} {vacancy} failed: {exc}")
                continue
            print('[batch-run dhfs]', symbol, vacancy, result["run_directory"].split("\\")[-1])