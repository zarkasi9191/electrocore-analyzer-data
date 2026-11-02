"""Sensitivity of the Kramers-Kronig verdict to the test settings (
Sections 3.4 and 3.5).

Writes
  results/kk_sensitivity.csv      chi2_KK of every analysed spectrum under each setting, noise level,
                                  chi2_KK/(2 sigma^2) and runs-test p
  results/kk_full_window.csv      the same settings on the full 10 Hz-100 kHz ferri/ferrocyanide spectra
  results/objective_windows.csv   objective window rule, software settings and signed R_k + C

Run:  python scripts/kk_sensitivity.py
"""
import csv
import numpy as np
from ecore_io import ROOT, load_fit_export, load_measurement
from ecore_kk import kk_test, kk_signed, window, noise_level, runs_test, objective_window

OUT = ROOT / "results"
OUT.mkdir(exist_ok=True)

SETTINGS = [
    ("software_M20_Rk_nonneg_unweighted", lambda f, Z: kk_test(f, Z)),
    ("signed_Rk", lambda f, Z: kk_signed(f, Z)),
    ("signed_Rk_plus_C", lambda f, Z: kk_signed(f, Z, C=True)),
    ("modulus_weighting_Rk_nonneg", lambda f, Z: kk_test(f, Z, weighting="modulus")),
    ("modulus_weighting_signed_Rk_plus_C", lambda f, Z: kk_signed(f, Z, weighting="modulus", C=True)),
    ("M10", lambda f, Z: kk_test(f, Z, 10)),
    ("M15", lambda f, Z: kk_test(f, Z, 15)),
    ("M25", lambda f, Z: kk_test(f, Z, 25)),
    ("M30", lambda f, Z: kk_test(f, Z, 30)),
    ("first_point_removed", lambda f, Z: kk_test(f[1:], Z[1:])),
]


def spectra(validated=True):
    s = {}
    if validated:
        s["dataset_A"] = load_fit_export("A")[:2]
        s["dataset_B"] = load_fit_export("B")[:2]
    for c in (10, 15, 20):
        f, Z = load_measurement(c)
        if validated:
            lo = 10 if c == 10 else 30          # validated windows of Section 3.5
            f, Z = window(f, Z, lo, 1e4)[:2]
        s[f"ferri_{c}_mmol_L"] = (f, Z)
    return s


def table(spec, extra=True):
    rows = []
    for name, (f, Z) in spec.items():
        r = {"spectrum": name, "f_min_Hz": round(float(f.min()), 2), "f_max_Hz": round(float(f.max()), 1), "N": len(f)}
        for key, fn in SETTINGS:
            r[key] = fn(f, Z)["chi2_kk"]
        if extra:
            sig = noise_level(Z)
            d = kk_test(f, Z)
            r["sigma_hat_percent"] = 100 * sig
            r["chi2_kk_over_2sigma2"] = r[SETTINGS[0][0]] / (2 * sig ** 2)
            r["runs_test_p_two_sided"] = min(1.0, 2 * min(runs_test(d["delta_re"]), runs_test(d["delta_im"])))
        rows.append(r)
    return rows


def write(path, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.4g}" if isinstance(v, float) else v) for k, v in r.items()})
    print("wrote", path.relative_to(ROOT))


if __name__ == "__main__":
    rows = table(spectra(True))
    write(OUT / "kk_sensitivity.csv", rows)
    for r in rows:
        print(f"{r['spectrum']:18s} chi2_KK={r[SETTINGS[0][0]]:.3g}  range={min(r[k] for k, _ in SETTINGS):.2g}"
              f"-{max(r[k] for k, _ in SETTINGS):.2g}  sigma={r['sigma_hat_percent']:.3f}%  ratio={r['chi2_kk_over_2sigma2']:.0f}")
    write(OUT / "kk_full_window.csv", table(spectra(False), extra=False))

    win = []
    for c in (10, 15, 20):
        f, Z = load_measurement(c)
        for label, test in [("software_settings", None),
                            ("signed_Rk_plus_C", lambda ff, zz: kk_signed(ff, zz, C=True)["chi2_kk"])]:
            res = objective_window(f, Z, test)
            t, lo, hi, fmin, fmax, v = res
            win.append({"spectrum": f"ferri_{c}_mmol_L", "test": label, "points_removed": t,
                        "removed_low": lo, "removed_high": hi, "f_min_Hz": round(fmin, 2),
                        "f_max_Hz": round(fmax, 1), "chi2_kk": v})
            print(f"{c} mmol/L {label:18s} window {fmin:.1f} Hz - {fmax:.0f} Hz, chi2_KK = {v:.3g}")
    write(OUT / "objective_windows.csv", win)
