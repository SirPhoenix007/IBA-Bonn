import atomic_transitions_batch as at

if __name__ == "__main__":
    atoms = ['U','Am', 'Np', 'Pb', 'Pu']
    shells = ['K', 'L1', 'L2', 'L3', 'M1', 'M2', 'M3', 'M4', 'M5']
    orbitals_fh = False
    energy_source = ''
    for symbol in atoms:
        for vacancy in shells:
            try:
                if orbitals_fh:
                    result = at.run(symbol, vacancy, orbitals='final-hole', verbose=True)
                else:
                    result = at.run(symbol, vacancy, verbose=True)
            except (ValueError, RuntimeError) as exc:
                print('[batch-run dhfs]', f"{symbol} {vacancy} failed: {exc}")
                continue
            print('[batch-run dhfs]', symbol, vacancy, result["run_directory"].split("\\")[-1])