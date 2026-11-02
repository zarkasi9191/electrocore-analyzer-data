"""Recompute every data-derived number reported for these data, and compare it with the reported value.

Each quantity is labelled with its topic (validation, sensitivity, model selection, parameter recovery).
"additional check" marks quantities that were reported with an earlier version of these data
(release 1.0.1) and are kept so that those results remain reproducible.

Run:  python scripts/reproduce_numbers.py      (writes results/reproduced_numbers.csv)
Numbers that require the ElectroCore software itself (the automatic ranking, the identifiability
penalties and the sensitivity analysis) are read from the exports / results files instead.
"""
import csv, math
import numpy as np
from scipy import stats
from ecore_io import ROOT, load_fit_export, load_measurement, sheet_dict, table
from ecore_kk import kk_test, window

checks = []
def check(item, reported, value, rel_tol=0.02, where=""):
    ok = math.isclose(value, reported, rel_tol=rel_tol, abs_tol=1e-12)
    checks.append([item, where, reported, value, "PASS" if ok else "FAIL"])

# ---------- Kramers-Kronig validation (Eqs. 1-3), software-equivalent unweighted fit
fA, ZA, ZfA = load_fit_export("A"); fB, ZB, ZfB = load_fit_export("B")
check("chi2_KK dataset A, M=20", 2.7e-5, kk_test(fA, ZA)["chi2_kk"], 0.03, "KK validation, dataset A")
check("chi2_KK dataset B, M=20", 7.29e-5, kk_test(fB, ZB)["chi2_kk"], 0.01, "KK validation, dataset B")
for M, a, b in [(10, 2.5e-5, 1.6e-4), (30, 2.1e-5, 6.4e-5)]:
    check(f"chi2_KK dataset A, M={M}", a, kk_test(fA, ZA, M)["chi2_kk"], 0.05, "KK sensitivity")
    check(f"chi2_KK dataset B, M={M}", b, kk_test(fB, ZB, M)["chi2_kk"], 0.05, "KK sensitivity")
check("chi2_KK dataset B without two highest-frequency points", 4.4e-5, kk_test(fB[:-2], ZB[:-2])["chi2_kk"], 0.03, "additional check")
rL = kk_test(fA, ZA, L="free")
check("dataset A with sign-free L: chi2_KK", 8.4e-6, rL["chi2_kk"], 0.03, "KK validation, dataset A")
check("dataset A with sign-free L: L (H)", -57e-6, rL["L"], 0.03, "KK validation, dataset A")
check("dataset B, |Z|^-1-weighted, L>=0", 7.0e-5, kk_test(fB, ZB, weighting="modulus", L="positive")["chi2_kk"], 0.03, "additional check")

# ferri/ferrocyanide spectra
art = {10: (4.1e-2, 7.6e-5, None), 15: (5.0e-2, 4.4e-4, 1.7e-5), 20: (2.3e-1, 1.4e-4, 6.1e-5)}
for c, (full, le10k, trimmed) in art.items():
    f, Z = load_measurement(c)
    check(f"{c} mmol/L, 10 Hz-100 kHz", full, kk_test(f, Z)["chi2_kk"], 0.03, "ferri/ferrocyanide validation")
    check(f"{c} mmol/L, 10 Hz-10 kHz", le10k, kk_test(*window(f, Z, 10, 1e4)[:2])["chi2_kk"], 0.03, "ferri/ferrocyanide validation windows")
    if trimmed:
        check(f"{c} mmol/L, 30 Hz-10 kHz", trimmed, kk_test(*window(f, Z, 30, 1e4)[:2])["chi2_kk"], 0.03, "ferri/ferrocyanide validation windows")
wfull = [kk_test(*load_measurement(c), weighting="modulus")["chi2_kk"] for c in (10, 15, 20)]
wval = [kk_test(*window(*load_measurement(10), 10, 1e4)[:2], weighting="modulus")["chi2_kk"]] + \
       [kk_test(*window(*load_measurement(c), 30, 1e4)[:2], weighting="modulus")["chi2_kk"] for c in (15, 20)]
check("weighted check, full window, lowest", 2.7e-2, min(wfull), 0.05, "additional check")
check("weighted check, full window, highest", 1.8e-1, max(wfull), 0.05, "additional check")
check("weighted check, validated windows, lowest", 1.6e-5, min(wval), 0.05, "KK sensitivity")
check("weighted check, validated windows, highest", 5.2e-5, max(wval), 0.05, "KK sensitivity")

# ---------- information criteria from the exported weighted chi-square (Eqs. 6-9, 14)
mA = sheet_dict("A", "Advanced_Metrics"); N = int(mA["N_Points"]); nobs = 2 * N
head, rows = table("A", "Auto_Fit_Ranking"); rk = {r[1].split(".")[0]: dict(zip(head, r)) for r in rows}
chi2w = {"8": mA["Chi_Squared_Weighted"], "7": rk["7"]["Chi2_red"] * (nobs - 3 - 1)}
aic = lambda c, P: nobs * math.log(c / nobs) + 2 * P
bic = lambda c, P: nobs * math.log(c / nobs) + P * math.log(nobs)
check("AIC M7 (dataset A)", -959.998, aic(chi2w["7"], 3), 1e-5, "information criteria, dataset A")
check("AIC M8 (dataset A)", -976.146, aic(chi2w["8"], 4), 1e-5, "information criteria, dataset A")
check("AICc M8 (dataset A)", -975.697, aic(chi2w["8"], 4) + 2 * 4 * 5 / (nobs - 4 - 1), 1e-5, "information criteria")
check("BIC M8 (dataset A)", -965.973, bic(chi2w["8"], 4), 1e-5, "information criteria")
check("Delta AIC M8-M7", -16.15, aic(chi2w["8"], 4) - aic(chi2w["7"], 3), 1e-3, "information criteria, dataset A")
check("Delta BIC M8-M7", -13.61, bic(chi2w["8"], 4) - bic(chi2w["7"], 3), 1e-3, "dataset A, selected circuit")
pA = {r[0]: r for r in table("A", "Fitting_Parameters")[1]}
n, se = pA["CPE_n"][1], pA["CPE_n"][3]; nu = nobs - 4 - 1
t = (1 - n) / se
check("t statistic on n", 4.47, t, 2e-3, "additional check")
check("t-test p (t distribution, nu=89)", 2.3e-5, 2 * stats.t.sf(t, nu), 0.03, "dataset A, selected circuit")
Fv = (chi2w["7"] - chi2w["8"]) / (chi2w["8"] / nu)
check("F statistic (1, 89)", 19.0, Fv, 5e-3, "additional check")
check("F-test p", 3.6e-5, stats.f.sf(Fv, 1, nu), 0.03, "additional check")
Rs, Rct, Q = pA["Rs"][1], pA["Rct"][1], pA["CPE_Q"][1]
Rp = Rs * Rct / (Rs + Rct); Ceff = Q ** (1 / n) * Rp ** ((1 - n) / n)
check("C_eff (Brug), pF", 31715, Ceff * 1e12, 1e-3, "dataset A, selected circuit")
check("R_p (ohm)", 494.7, Rp, 1e-3, "additional check")
check("M8 R_s deviation from measured 979 Ohm (%)", -0.2, 100 * (Rs / 979 - 1), 0.2, "dataset A, selected circuit")
check("M8 R_1 deviation from measured 991 Ohm (%)", 1.1, 100 * (Rct / 991 - 1), 0.05, "dataset A, selected circuit")
check("C_eff deviation from measured 32.2 nF (%)", -1.5, 100 * (Ceff * 1e9 / 32.2 - 1), 0.05, "dataset A, selected circuit")

# ---------- dataset B parameter recovery
pB = {r[0]: r for r in table("B", "Fitting_Parameters")[1]}
mB = sheet_dict("B", "Advanced_Metrics")
check("AIC M13 (dataset B)", -1021.41, mB["AIC"], 1e-5, "information criteria")
# export names: Rct/Cdl form the 466 nF arc (R1, C1), R2/C2 the 32.2 nF arc; capacitances exported in pF.
# Reference values are the measured component values.
for lab, key, ref, scale, art_dev in [("R_s", "Rs", 997, 1, 0.13), ("R_1", "Rct", 991, 1, -0.83), ("C_1 (nF)", "Cdl", 466, 1e-3, 2.88),
                                      ("R_2", "R2", 998, 1, -2.17), ("C_2 (nF)", "C2", 32.2, 1e-3, 4.23)]:
    v = pB[key][1] * scale
    check(f"dataset B {lab}: deviation from measured value (%)", art_dev, 100 * (v / ref - 1), 0.02, "dataset B, parameter recovery")

# ---------- residual diagnostics (MV 3), recomputed from the exported fit
dw = lambda e: float(np.sum(np.diff(e) ** 2) / np.sum(e ** 2))
DW, KU, QQ, SWP = [], [], [], []
for f, Z, Zf in (load_fit_export("A"), load_fit_export("B")):
    raw = Z - Zf                                   # Durbin-Watson: raw residual components, ordered by f
    DW += [dw(raw.real), dw(raw.imag)]
    for e in (raw.real / np.abs(Z), raw.imag / np.abs(Z)):   # shape statistics: normalized residuals
        KU.append(float(stats.kurtosis(e, bias=False))); SWP.append(float(stats.shapiro(e).pvalue))
        osm, osr = stats.probplot(e, dist="norm")[0]; QQ.append(float(np.corrcoef(osm, osr)[0, 1] ** 2))
check("Durbin-Watson, lowest component", 0.09, min(DW), 0.06, "residual diagnostics")
check("Durbin-Watson, highest component", 0.17, max(DW), 0.03, "residual diagnostics")
check("excess kurtosis, lowest", 3.4, min(KU), 0.03, "residual diagnostics")
check("excess kurtosis, highest", 11.7, max(KU), 0.03, "residual diagnostics")
check("Q-Q R^2, lowest", 0.55, min(QQ), 0.03, "additional check")
checks.append(["Shapiro-Wilk p, largest (reported: p <= 1e-4)", "residual diagnostics", 1e-4, max(SWP), "PASS" if max(SWP) <= 1.05e-4 else "FAIL"])

# ---------- sensitivity of the KK verdict
from kk_sensitivity import SETTINGS, spectra, table as kk_table
from ecore_kk import objective_window, kk_signed
S11 = {  # printed values, columns: A, B, 10, 15, 20 mmol/L (validated windows)
    "software_M20_Rk_nonneg_unweighted": (2.70e-5, 7.29e-5, 7.60e-5, 1.73e-5, 6.09e-5),
    "signed_Rk": (4.36e-6, 2.91e-5, 9.80e-5, 1.26e-5, 3.96e-5),
    "signed_Rk_plus_C": (4.36e-6, 2.91e-5, 1.16e-4, 9.69e-6, 3.74e-5),
    "modulus_weighting_Rk_nonneg": (2.56e-5, 7.01e-5, 5.24e-5, 1.57e-5, 1.57e-5),
    "modulus_weighting_signed_Rk_plus_C": (4.19e-6, 2.85e-5, 2.30e-5, 4.60e-6, 9.47e-6),
    "M10": (2.53e-5, 1.60e-4, 7.99e-5, 2.49e-5, 6.20e-5),
    "M15": (6.48e-5, 1.14e-4, 7.85e-5, 1.77e-5, 6.16e-5),
    "M25": (1.87e-5, 6.34e-5, 7.84e-5, 1.69e-5, 6.11e-5),
    "M30": (2.11e-5, 6.44e-5, 7.68e-5, 1.73e-5, 6.08e-5),
    "first_point_removed": (3.18e-5, 7.26e-5, 8.75e-5, 1.94e-5, 6.36e-5),
    "sigma_hat_percent": (0.031, 0.029, 0.10, 0.055, 0.044),
    "chi2_kk_over_2sigma2": (145, 437, 36, 29, 159),
}
rows = kk_table(spectra(True))
for key, vals in S11.items():
    for r, v in zip(rows, vals):
        tol = 0.03 if key == "sigma_hat_percent" else (0.02 if key == "chi2_kk_over_2sigma2" else 0.006)
        check(f"{r['spectrum']}: {key}", v, r[key], tol, "KK sensitivity")
for c, fmin, fmax in [(10, 10.0, 10481), (15, 17.6, 12649), (20, 14.6, 10481)]:
    f, Z = load_measurement(c)
    t, lo, hi, a, b, v = objective_window(f, Z)
    check(f"{c} mmol/L objective window, lower limit (Hz)", fmin, a, 0.01, "objective window rule")
    check(f"{c} mmol/L objective window, upper limit (Hz)", fmax, b, 0.01, "objective window rule")
up = [objective_window(*load_measurement(c), lambda ff, zz: kk_signed(ff, zz, C=True)["chi2_kk"])[4] for c in (10, 15, 20)]
check("objective window with signed R_k + C, lowest upper limit (kHz)", 15, min(up) / 1e3, 0.03, "ferri/ferrocyanide validation")
check("objective window with signed R_k + C, highest upper limit (kHz)", 32, max(up) / 1e3, 0.03, "ferri/ferrocyanide validation")

# ---------- automatic search on the ferri/ferrocyanide windows (archived output)
rk_file = ROOT / "results" / "ferri_ranking_M1-M15.csv"
if rk_file.exists():
    with open(rk_file, newline="") as fh:
        rk = [r for r in csv.DictReader(fh) if r["rank"] == "1"]
    for r, (model, aicpen) in zip(rk, [("M15", -559.84), ("M4", -565.30), ("M9", -610.18)]):
        checks.append([f"{r['spectrum']}: first-ranked circuit (archived search output)", "ferri/ferrocyanide model search",
                       f"{model}", r["model"], "PASS" if r["model"] == model else "FAIL"])
        check(f"{r['spectrum']}: AIC_pen of first-ranked circuit (archived)", aicpen, float(r["AIC_pen"]), 1e-4, "ferri/ferrocyanide model search")

# ---------- selection criteria on the passive networks
from ranking_ablation import CRITERIA, load as load_ranking
expected = {"lowest chi2_nu": ("M9", "M9"), "lowest AIC": ("M9", "M9"), "lowest AICc": ("M9", "M9"),
            "lowest BIC": ("M9", "M9"), "lowest AIC + penalty, no tiers": ("M9", "M13"),
            "lowest BIC + penalty, no tiers": ("M13", "M13"),
            "default rule: tiers, then AIC_pen (software rank)": ("M8", "M13")}
for name, key in CRITERIA:
    for ds, exp in zip(("A", "B"), expected[name]):
        got = sorted(load_ranking(ds), key=key)[0]["model"]
        checks.append([f"dataset {ds}: circuit selected by {name}", "selection-criterion comparison", exp, got, "PASS" if got == exp else "FAIL"])
rA = {r["model"]: r for r in load_ranking("A")}
check("dataset A: AIC_pen advantage of M9 over M8 without tiers", 184.6,
      (rA["M8"]["AIC"] + rA["M8"]["penalty"]) - (rA["M9"]["AIC"] + rA["M9"]["penalty"]), 1e-3, "selection-criterion comparison")

out = ROOT / "results" / "reproduced_numbers.csv"
with open(out, "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh); w.writerow(["quantity", "topic", "reported value", "recomputed", "status"]); w.writerows(checks)
nfail = sum(1 for c in checks if c[4] == "FAIL")
for c in checks:
    if isinstance(c[3], float):
        print(f"{c[4]:>5}  {c[0]:<62} reported {c[2]:<10g} recomputed {c[3]:.6g}  [{c[1]}]")
    else:
        print(f"{c[4]:>5}  {c[0]:<62} reported {c[2]!s:<10} recomputed {c[3]!s}  [{c[1]}]")
print(f"\n{len(checks)} quantities, {nfail} failed -> {out}")
