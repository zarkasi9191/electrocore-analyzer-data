"""Additional checks made with the electrocore analysis package (see ferri_ranking.py).

1. Information criteria under model-dependent IRLS weights (Section 2.4): the Gaussian log-likelihood
   with variances alpha^2 |Z_model,i|^2 contains the term sum(ln d_i), which differs between candidates
   and is omitted from the information criteria. Its size is computed for the leading candidates of datasets A and B,
   together with the AIC obtained with fixed weights |Z_exp|^2.            -> results/likelihood_weight_term.csv
2. Parameters of M7 on dataset A (Section 3.1).                             -> printed
3. First-ranked circuit of the ferri/ferrocyanide spectra on alternative windows (Section 3.5) and the
   charge-transfer resistance of M4 on each window.                         -> results/ferri_window_sensitivity.csv

Run:  PYTHONPATH=<path to electrocore-eis> python scripts/package_rerun/audit_checks.py
"""
import csv
import sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from ecore_io import ROOT, load_fit_export, load_measurement            # noqa: E402
from ecore_kk import kk_test, kk_signed, window, objective_window       # noqa: E402
from electrocore.circuits import library                                # noqa: E402
from electrocore.fitting import fit                                     # noqa: E402
from electrocore.workflow import analyse                                # noqa: E402

lib = library()
OUT = ROOT / "results"

# 1. omitted log-weight term
rows = []
for ds, models in [("A", ["M7", "M8", "M2", "M9"]), ("B", ["M13", "M14", "M9"])]:
    f, Z, _ = load_fit_export(ds)
    ref = None
    for m in models:
        r = fit(lib[m], f, Z, "modulus", n_starts=12)
        rf = fit(lib[m], f, Z, "modulus", n_starts=12, irls=False)
        lnd = float(2 * np.sum(np.log(np.abs(r.Z_fit) ** 2)))
        if ref is None:
            ref = (r.aic, lnd, rf.aic)
        rows.append({"dataset": ds, "model": m, "AIC_IRLS": f"{r.aic:.2f}",
                     "dAIC_vs_" + models[0]: f"{r.aic - ref[0]:.2f}",
                     "omitted_term_difference": f"{lnd - ref[1]:.4f}",
                     "AIC_fixed_Zexp_weights": f"{rf.aic:.2f}",
                     "dAIC_fixed_weights": f"{rf.aic - ref[2]:.2f}"})
        print(rows[-1])
with open(OUT / "likelihood_weight_term.csv", "w", newline="") as fh:
    keys = sorted({k for r in rows for k in r}, key=lambda k: list(rows[0]).index(k) if k in rows[0] else 99)
    w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(rows)

# 2. M7 on dataset A
f, Z, _ = load_fit_export("A")
p = fit(lib["M7"], f, Z, "modulus", n_starts=12).params
print("M7, dataset A:", {k: round(v, 12) for k, v in p.items()},
      "deviations (%):", round(100 * (p["R0"] / 979 - 1), 2), round(100 * (p["R1"] / 991 - 1), 2),
      round(100 * (p["C1"] / 32.2e-9 - 1), 2))

# 3. window sensitivity of the ferri/ferrocyanide ranking
cand = {k: v for k, v in lib.items() if int(k[1:]) <= 15}
rows = []
for c in (10, 15, 20):
    f, Z = load_measurement(c)
    N = len(f)
    t, lo, hi, *_ = objective_window(f, Z)
    t2, lo2, hi2, *_ = objective_window(f, Z, lambda ff, zz: kk_signed(ff, zz, C=True)["chi2_kk"])
    wins = {"manual": window(f, Z, 10 if c == 10 else 30, 1e4)[:2],
            "objective, software KK": (f[lo:N - hi], Z[lo:N - hi]),
            "objective, signed R_k + C": (f[lo2:N - hi2], Z[lo2:N - hi2])}
    for lab, (fw, Zw) in wins.items():
        kk = kk_test(fw, Zw)["chi2_kk"]
        rep = analyse(fw, Zw, candidates=cand, validate_first=False)
        top = rep.candidates[0]
        m4 = [x for x in rep.candidates if x.name == "M4"][0]
        se = dict(zip(m4.fit.circuit.param_names, m4.fit.se))
        rows.append({"spectrum": f"ferri_{c}_mmol_L", "window": lab, "f_min_Hz": round(float(fw.min()), 1),
                     "f_max_Hz": round(float(fw.max()), 0), "N": len(fw), "first_ranked": top.name,
                     "first_ranked_ratio_to_kk": f"{np.mean(np.abs(top.fit.residual_rel) ** 2) / kk:.3g}",
                     "supported_set": " ".join(x.name for x in rep.candidates if x.supported),
                     "M4_Rct_ohm": f"{m4.fit.params['R1']:.0f}",
                     "M4_Rct_SE_ohm": f"{se['R1']:.0f}" if np.isfinite(se["R1"]) else "",
                     "M4_Rct_times_c_kohm_mmol_L": f"{m4.fit.params['R1'] * c / 1e3:.1f}"})
        print(rows[-1])
with open(OUT / "ferri_window_sensitivity.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print("wrote results/likelihood_weight_term.csv and results/ferri_window_sensitivity.csv")
