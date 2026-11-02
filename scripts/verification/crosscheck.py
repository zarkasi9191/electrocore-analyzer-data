"""Independent cross-check of the analysis engine with impedance.py (Murbach et al. 2020).
CNLS with modulus weighting and the Lin-KK test of impedance.py are applied to the same exported
spectra and compared with the values exported by ElectroCore Analyzer."""
import sys, csv, warnings
from pathlib import Path
warnings.filterwarnings('ignore')
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np
from impedance.models.circuits import CustomCircuit
from impedance.validation import linKK
import impedance.validation as _iv
_iv.circuit_elements['np'] = np
from ecore_io import load_fit_export
from ecore_kk import kk_test
P = str(Path(__file__).resolve().parents[2] / 'data' / 'processed') + '/'
rows = []
def ec(ds):
    return {r['Parameter']: float(r['Value']) for r in csv.DictReader(open(P + f'dataset{ds}_selected_fit_parameters.csv'))}
for ds, circ, guess, names, scale in [
        ('A', 'R0-p(R1,CPE1)', [980, 1000, 3e-8, 0.98], ['Rs', 'Rct', 'CPE_Q', 'CPE_n'], None),
        ('B', 'R0-p(R1,C1)-p(R2,C2)', [1000, 1000, 4.7e-7, 1000, 3.3e-8], ['Rs', 'Rct', 'Cdl', 'R2', 'C2'], None)]:
    f, Z, _ = load_fit_export(ds)
    cc = CustomCircuit(circ, initial_guess=guess)
    cc.fit(f, Z, weight_by_modulus=True)
    e = ec(ds)
    print(ds, circ, list(e))
    for nm, v in zip(names, cc.parameters_):
        ref = e.get(nm)
        if ref is None:
            continue
        if nm in ('Cdl', 'C2'):
            ref = ref * 1e-12          # exported in pF
        rows.append(dict(dataset=ds, circuit=circ, parameter=nm, electrocore=ref, impedance_py=v,
                         diff_pct=100 * (v - ref) / ref))
        print('  %-6s EC %.6g  impy %.6g  diff %+.3f %%' % (nm, ref, v, 100 * (v - ref) / ref))
    # Lin-KK
    M, mu, Zk, rr, ri = linKK(f, Z, c=0.85, max_M=50, fit_type='complex', add_cap=False)
    chi2_impy = float(np.mean(rr ** 2 + ri ** 2))
    chi2_ec = kk_test(f, Z, 20)['chi2_kk']
    M20 = linKK(f, Z, c=0.0, max_M=20, fit_type='complex', add_cap=False)  # c=0 -> runs to max_M
    chi2_impy20 = float(np.mean(M20[3] ** 2 + M20[4] ** 2))
    print('  KK: ElectroCore M=20 %.3g | impedance.py M=%d (mu<0.85) %.3g | impedance.py M=%d %.3g' % (chi2_ec, M, chi2_impy, M20[0], chi2_impy20))
    rows.append(dict(dataset=ds, circuit='Lin-KK', parameter=f'chi2_KK (ElectroCore M=20 / impedance.py M={M} / M={M20[0]})',
                     electrocore=chi2_ec, impedance_py=chi2_impy, diff_pct=chi2_impy20))
with open(Path(__file__).resolve().parents[2] / 'results' / 'crosscheck_impedance_py.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
