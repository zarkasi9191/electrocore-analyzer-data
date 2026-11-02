"""Known-answer simulation: why do conventional criteria fail on the measured networks?

Synthetic spectra are generated from the two built networks (component values of Section 3.1) on the
measured frequency grids, with two error models:
  white      proportional complex Gaussian noise, relative standard deviation s per component
  signature  the same noise plus the structured deviation of the analyzer, taken as the relative
             residual of the measured spectrum about its own fit by the built circuit
All 15 default candidates (M1-M15) are fitted with the re-implementation of the software rules
(electrocore-eis, which reproduces the software rankings of datasets A and B) and the circuit chosen by
the lowest chi2_nu, AIC, AICc and BIC is compared with the tier-gated ranking.
Output: results/sim_signature.csv (one row per spectrum)."""
import csv
import sys
from multiprocessing import Pool
from pathlib import Path
import os
if os.environ.get('ELECTROCORE_EIS'):
    sys.path.insert(0, os.environ['ELECTROCORE_EIS'])
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np
from ecore_io import load_fit_export
from electrocore.circuits import library
from electrocore.fitting import fit
from electrocore.identifiability import assess
from electrocore.ranking import rank, baseline_choice

LIB = {k: v for k, v in library().items() if int(k[1:]) <= 15}
TRUE = {'A': ('M7', dict(R0=979.0, R1=991.0, C1=32.2e-9)),
        'B': ('M13', dict(R0=997.0, R1=991.0, C1=466e-9, R2=998.0, C2=32.2e-9))}
CORRECT = {'A': {'M7', 'M8'}, 'B': {'M13', 'M14'}}       # same topology (C or CPE)
LEVELS = [3e-4, 3e-3]                                    # 0.03 % (measured) and 0.3 %
MODELS = ['white', 'signature']
REPS = int(sys.argv[1]) if len(sys.argv) > 1 else 50
OUT = Path(__file__).resolve().parents[2] / 'results'


def base(ds):
    f, Z, _ = load_fit_export(ds)
    name, th = TRUE[ds]
    c = LIB[name]
    Zt = c.impedance(f, th)
    r = fit(c, f, Z, n_starts=8)                         # built circuit fitted to the measured spectrum
    Zf = c.impedance(f, dict(zip(c.param_names, r.theta)))
    sig = (Z - Zf) / np.abs(Zf)                          # relative structured deviation (+ its noise)
    return f, Zt, sig


BASE = {ds: base(ds) for ds in ('A', 'B')}


def task(args):
    ds, model, s, rep = args
    f, Zt, sig = BASE[ds]
    rng = np.random.default_rng([ord(ds), MODELS.index(model), LEVELS.index(s), rep])
    # relative standard deviation s per component (real and imaginary), as for the noise estimator sigma_hat
    noise = s * np.abs(Zt) * (rng.standard_normal(len(f)) + 1j * rng.standard_normal(len(f)))
    Z = Zt + noise + (sig * np.abs(Zt) if model == 'signature' else 0)
    fits, ids = [], []
    for n, c in LIB.items():
        try:
            r = fit(c, f, Z, n_starts=6); fits.append(r); ids.append(assess(r))
        except Exception:
            pass
    rk = rank(fits, ids)
    row = dict(dataset=ds, model=model, level=s, rep=rep, tiered=rk[0].name, tiered_tier=rk[0].tier)
    for k in ('chi2', 'aic', 'aicc', 'bic'):
        row[k] = baseline_choice(fits, k)
    row['aicpen_notier'] = min(rk, key=lambda x: x.aic_pen).name
    return row


if __name__ == '__main__':
    tasks = [(ds, m, s, r) for ds in ('A', 'B') for m in MODELS for s in LEVELS for r in range(REPS)]
    with Pool(2) as p:
        rows = p.map(task, tasks, chunksize=4)
    with open(OUT / 'sim_signature.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    # summary
    print('ds model level  chi2 aic aicc bic aicpen tiered  (% correct topology)')
    for ds in ('A', 'B'):
        for m in MODELS:
            for s in LEVELS:
                R = [r for r in rows if r['dataset'] == ds and r['model'] == m and r['level'] == s]
                pc = lambda k: 100 * np.mean([r[k] in CORRECT[ds] for r in R])
                print(ds, m, s, *['%5.0f' % pc(k) for k in ('chi2', 'aic', 'aicc', 'bic', 'aicpen_notier', 'tiered')])
