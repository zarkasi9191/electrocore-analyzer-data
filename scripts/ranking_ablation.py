"""Which circuit each selection criterion picks on the two passive networks (
upper part; Sections 3.2 and 3.4). Uses only the rankings exported by the software.

Criteria: lowest reduced chi-square, lowest AIC, AICc or BIC (no penalty, no tiers), lowest AIC + penalty
or BIC + penalty without tiers, and the default rule (tiers, then penalized AIC; the software rank).
Writes results/ranking_ablation.csv.   Run: python scripts/ranking_ablation.py
"""
import csv
from ecore_io import ROOT

TRUE = {"A": "M7", "B": "M13"}
CRITERIA = [
    ("lowest chi2_nu", lambda r: r["chi2_nu"]),
    ("lowest AIC", lambda r: r["AIC"]),
    ("lowest AICc", lambda r: r["AICc"]),
    ("lowest BIC", lambda r: r["BIC"]),
    ("lowest AIC + penalty, no tiers", lambda r: r["AIC"] + r["penalty"]),
    ("lowest BIC + penalty, no tiers", lambda r: r["BIC"] + r["penalty"]),
    ("default rule: tiers, then AIC_pen (software rank)", lambda r: r["rank"]),
]


def load(ds):
    rows = []
    with open(ROOT / "data" / "processed" / f"dataset{ds}_automatic_ranking.csv", newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            rows.append({"model": "M" + r["Model"].split(".")[0], "rank": int(r["Rank"]),
                         "chi2_nu": float(r["Chi2_red"]), "AIC": float(r["AIC"]), "AICc": float(r["AICc"]),
                         "BIC": float(r["BIC"]), "penalty": float(r["Identifiability_Penalty"])})
    return rows


if __name__ == "__main__":
    out = []
    for name, key in CRITERIA:
        row = {"criterion": name}
        for ds in ("A", "B"):
            order = [r["model"] for r in sorted(load(ds), key=key)]
            row[f"dataset_{ds}_selected"] = order[0]
            row[f"dataset_{ds}_rank_of_true_{TRUE[ds]}"] = order.index(TRUE[ds]) + 1
        out.append(row)
        print(f"{name:52s} A: {row['dataset_A_selected']:4s} (true M7 rank {row['dataset_A_rank_of_true_M7']:2d})   "
              f"B: {row['dataset_B_selected']:4s} (true M13 rank {row['dataset_B_rank_of_true_M13']:2d})")
    path = ROOT / "results" / "ranking_ablation.csv"
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
    print("wrote", path.relative_to(ROOT))
