"""Automatic search over M1-M15 on the validated ferri/ferrocyanide windows (archived in results/ferri_ranking_M1-M15.csv).

Requires the `electrocore` Python package (electrocore-eis v2.0.0), a re-implementation of the
ElectroCore Analyzer fitting, identifiability and ranking rules that reproduces the software rankings
of datasets A and B. The package is not part of this data release; it is available from the
corresponding author on request. The output of this script is archived in
results/ferri_ranking_M1-M15.csv and
results/ferri_ranking_parameters.csv.

Run:  PYTHONPATH=<path to electrocore-eis> python scripts/package_rerun/ferri_ranking.py
"""
import csv
import sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from ecore_io import ROOT, load_measurement   # noqa: E402
from ecore_kk import window, kk_test          # noqa: E402
from electrocore.circuits import library      # noqa: E402
from electrocore.workflow import analyse      # noqa: E402

prm = []
lib = {k: v for k, v in library().items() if int(k[1:]) <= 15}
rows = []
for c in (10, 15, 20):
    f, Z = load_measurement(c)
    lo = 10 if c == 10 else 30
    fw, Zw = window(f, Z, lo, 1e4)[:2]
    kk = kk_test(fw, Zw)["chi2_kk"]
    rep = analyse(fw, Zw, candidates=lib, validate_first=False)
    for cand in rep.candidates:
        ratio = float(np.mean(np.abs(cand.fit.residual_rel) ** 2) / kk)
        rows.append({"spectrum": f"ferri_{c}_mmol_L", "rank": cand.rank, "model": cand.name,
                     "circuit": lib[cand.name].text, "P": cand.fit.P,
                     "chi2_nu": f"{cand.fit.chi2_nu:.4g}", "AIC": f"{cand.fit.aic:.2f}",
                     "penalty": f"{cand.ident.penalty:.2f}", "AIC_pen": f"{cand.aic_pen:.2f}",
                     "tier": cand.tier, "supported": cand.supported,
                     "ratio_to_kk": f"{ratio:.3g}"})
        for nm, v, e in zip(cand.fit.circuit.param_names, cand.fit.theta, cand.fit.se):
            prm.append({"spectrum": f"ferri_{c}_mmol_L", "model": cand.name, "parameter": nm,
                        "value": f"{v:.5g}", "standard_error": f"{e:.3g}" if np.isfinite(e) else "",
                        "singular_jacobian": cand.fit.singular})
        if cand.rank <= 4:
            print(c, cand.rank, cand.name, cand.fit.P, rows[-1]["AIC"], rows[-1]["penalty"],
                  rows[-1]["AIC_pen"], cand.tier, rows[-1]["ratio_to_kk"])
out = ROOT / "results" / "ferri_ranking_M1-M15.csv"
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader(); w.writerows(rows)
print("wrote", out.relative_to(ROOT))
out = ROOT / "results" / "ferri_ranking_parameters.csv"
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(prm[0]))
    w.writeheader(); w.writerows(prm)
print("wrote", out.relative_to(ROOT))
