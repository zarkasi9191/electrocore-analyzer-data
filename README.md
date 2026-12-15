# ElectroCore Analyzer: supplementary data and analysis scripts

Supplementary data and reproduction scripts for the ElectroCore Analyzer, a low-cost (AD5941-based)
electrochemical impedance platform whose software validates each spectrum with a linear Kramers–Kronig (KK)
test before fitting and ranks equivalent circuits with identifiability tiers.

The release contains

* the original ElectroCore Analyzer exports and plain CSV versions of
  (i) two passive networks of discrete components, Rs–(R1‖C1) (dataset A) and Rs–(R1‖C1)–(R2‖C2)
  (dataset B), used as known-answer tests, and
  (ii) three equimolar ferri/ferrocyanide spectra (10, 15 and 20 mmol/L in 0.1 mol/L KCl, 29–31 °C)
  measured on a planar copper three-electrode sensor;
* Python scripts that recompute every data-derived number reported for these data (138 quantities, with a
  PASS/FAIL report), the sensitivity of the KK verdict to the test settings, the comparison of selection
  criteria, and that regenerate the data figures;
* archived outputs of the automatic model search that require the ElectroCore software or its analysis
  package.

The ElectroCore Analyzer software, firmware and board files are **not** included. They are available from
the corresponding author (Didik R. Santoso, dieks@ub.ac.id) on reasonable request.

## Quick start

```bash
pip install -r requirements.txt
python scripts/reproduce_all.py
```

This takes about 20 s. `reproduce_numbers.py` prints one line per quantity with the reported value, the
recomputed value and its topic, and writes `results/reproduced_numbers.csv`. All 138 quantities reproduce
the reported values.

## Contents

```
data/
  raw/                           original ElectroCore Analyzer v2.1 exports (unchanged)
    dataset_A/                   passive Rs-(R1||C1) network
    dataset_B/                   passive Rs-(R1||C1)-(R2||C2) network
    ferri_ferrocyanide/          10, 15 and 20 mmol/L equimolar K3/K4[Fe(CN)6] spectra
  processed/                     the same data as plain CSV (scripts/export_csv.py)
results/
  reproduced_numbers.csv         every data-derived number, recomputed, with topic and PASS/FAIL
  kk_sensitivity.csv             chi2_KK under alternative KK settings, noise level, runs test
  kk_full_window.csv             the same settings on the full 10 Hz-100 kHz ferri/ferrocyanide spectra
  objective_windows.csv          objective window rule (fewest edge points removed so that chi2_KK < 1e-4)
  ferri_ranking_M1-M15.csv       automatic search on the validated ferri/ferrocyanide windows
  ferri_ranking_parameters.csv   fitted parameters and standard errors of every candidate in that search
  ferri_window_sensitivity.csv   first-ranked circuit and R_ct of M4 on alternative windows
  ranking_ablation.csv           circuit selected by chi2_nu, AIC, AICc, BIC, penalized scores and the tiered rule
  likelihood_weight_term.csv     size of the log-weight term omitted from the information criteria under IRLS
  sensitivity_analysis.csv       selected circuit under varied penalty thresholds
  correlation_M13_datasetB.csv   parameter correlation matrix of M13, dataset B
  correlation_M14_datasetB.csv   parameter correlation matrix of M14, dataset B
scripts/
  ecore_io.py                    readers for the exports
  ecore_kk.py                    linear Voigt KK test, signed variant with series C, noise estimator,
                                 runs test, objective window rule
  export_csv.py                  raw exports -> data/processed/*.csv
  kk_sensitivity.py              KK sensitivity tables -> results/kk_*.csv, objective_windows.csv
  ranking_ablation.py            selection-criterion comparison -> results/ranking_ablation.csv
  reproduce_numbers.py           recomputes the reported numbers -> results/reproduced_numbers.csv
  plotstyle.py                   common figure style (sans-serif, 174 mm width)
  plot_passive_networks.py       figures/passive_networks.*
  plot_model_selection.py        figures/model_selection.*
  plot_ferri_ferrocyanide.py     figures/ferri_ferrocyanide.*
  plot_interface.py              figures/interface_overview.png from the screenshots in figures/interface/
  plot_manuscript_figures.py     figures/manuscript_style/* (data figures in the style of the article)
  reproduce_all.py               runs all of the above
  software_rerun/                headless re-execution of the ElectroCore routines (needs the software source;
                                 used for sensitivity_analysis.csv and the correlation matrices)
  package_rerun/                 ferri_ranking.py and audit_checks.py (need the electrocore analysis package;
                                 used for ferri_ranking_*.csv, ferri_window_sensitivity.csv, likelihood_weight_term.csv)
  verification/                  crosscheck.py (impedance.py cross-check -> results/crosscheck_impedance_py.csv) and
                                 sim_signature.py (known-answer simulation -> results/sim_signature.csv); see its README
figures/
  interface/                     unaltered light-theme screenshots of the software
  interface_overview.png         the four windows with enlarged regions
  passive_networks.*             fits, fit residuals and KK residuals of datasets A and B
  model_selection.*              raw and penalized AIC of all candidates; correlation matrices of M13 and M14
  ferri_ferrocyanide.*           ferri/ferrocyanide spectra and KK residuals on the full and validated windows
```

## What each result is based on

| Result | Data | Script / file |
|---|---|---|
| KK validation of datasets A and B; masked points of dataset A | `dataset_A`, `dataset_B` | `reproduce_numbers.py`, `plot_passive_networks.py` |
| Selected circuits, information criteria, parameter recovery | `dataset_A`, `dataset_B` | `reproduce_numbers.py`, `plot_model_selection.py`, `results/correlation_*.csv` |
| Residual diagnostics (Durbin–Watson, kurtosis, Shapiro–Wilk) | `dataset_A`, `dataset_B` | `reproduce_numbers.py` |
| Sensitivity of the KK verdict (M, signed R_k, series C, weighting, first frequency), noise level | all spectra | `kk_sensitivity.py` |
| Selection by chi2_nu, AIC, AICc, BIC, penalized scores and the tiered rule | `dataset_A`, `dataset_B` | `ranking_ablation.py` |
| Selection under varied penalty thresholds | `dataset_A`, `dataset_B` | `results/sensitivity_analysis.csv` (`software_rerun/`) |
| Log-weight term of the likelihood; M7 parameters of dataset A | `dataset_A`, `dataset_B` | `package_rerun/audit_checks.py` |
| Validated and objective windows of the ferri/ferrocyanide spectra | `ferri_ferrocyanide/*.xlsx` | `plot_ferri_ferrocyanide.py`, `kk_sensitivity.py` |
| Automatic model search on the ferri/ferrocyanide windows | `ferri_ferrocyanide/*.xlsx` | `results/ferri_ranking_*.csv`, `ferri_window_sensitivity.csv` (`package_rerun/`) |
| Interface overview | `figures/interface/*.png` | `plot_interface.py` |
| Independent cross-check of fitted parameters and KK statistic (impedance.py) | `dataset_A`, `dataset_B` | `verification/crosscheck.py` |
| Known-answer simulation with white noise and with the measured instrument deviation | `dataset_A`, `dataset_B` | `results/sim_signature.csv` (`verification/sim_signature.py`) |

## Data description

**Sign convention.** Z = Z′ + jZ″, so a capacitive point has Z″ < 0. In the fitted-session exports
(`Hasil_Fitting_*.xlsx`, sheet `Fitted_Data`) the column `Z_Imag` is Z″ (negative). In the measurement
exports (`PLN_*_mM.xlsx`, sheet `EIS_Data`) the column `Z_Imag` is −Z″ (positive). All CSV files in
`data/processed/` use Z″. File names keep "mM" (mmol/L) from the original exports.

**Dataset A.** Discrete-component network Rs–(R1 ∥ C1); measured component values Rs = 979 Ω,
R1 = 991 Ω, C1 = 32.2 nF; 10 Hz–100 kHz. Three neighbouring points between 47.1 and 68.7 kHz were masked
at inspection (instrument range boundary); the export contains the 47 retained points.

**Dataset B.** Rs–(R1 ∥ C1)–(R2 ∥ C2); Rs = 997 Ω, R1 = 991 Ω, R2 = 998 Ω, C1 = 466 nF, C2 = 32.2 nF;
50 points, 10 Hz–100 kHz. In the export the 466 nF arc is named `Rct`/`Cdl` and the 32.2 nF arc
`R2`/`C2` (capacitances in pF); the description above calls them R1/C1 and R2/C2.
The component values of both networks were measured with ElectroCore Analyzer itself (no second
instrument was used) and are not traceably calibrated; they serve only as an internal consistency check.

**Ferri/ferrocyanide.** Equimolar K3[Fe(CN)6]/K4[Fe(CN)6] at 10, 15 and 20 mmol/L in 0.1 mol/L KCl,
prepared from 100 mmol/L stock solutions, measured at 29–31 °C on a planar copper three-electrode
sensor on a printed circuit board (working electrode 7.0 mm in diameter; gap 0.2 mm; 2.0 mm wide annulus
divided into counter- and reference-electrode segments, area ratio 60:40). Settings: 10 Hz–100 kHz,
50 logarithmically spaced points, 10 mV amplitude, 0 mV bias, TIA resistance 1 kΩ, PGA gain 1.5
(`data/processed/ferri_ferrocyanide_measurement_settings.csv`). The sweep runs from low to high frequency.

**Instrument.** AD5941-based ElectroCore analyzer with a XIAO RP2040 host module; host software
ElectroCore Analyzer v2.1 (Python 3.9.13). All fits use modulus weighting with IRLS.

## What is recomputed and what is taken from the software

* **Recomputed independently** (`reproduce_numbers.py`, `kk_sensitivity.py`): all Kramers–Kronig
  statistics, including the dependence on M, signed R_k with and without a series capacitance, |Z|⁻¹
  weighting, removal of the first frequency, the noise level σ̂, the runs test and the objective
  windows; AIC, AICc, BIC, ΔAIC and ΔBIC; the circuit selected by each criterion on the networks; the
  t-test on n; the Brug capacitance; the deviations of the parameters from the measured component values;
  the Durbin–Watson, kurtosis and Shapiro–Wilk statistics. `ecore_kk.kk_test` reproduces the χ²_KK
  exported by the software (dataset B: 7.29 × 10⁻⁵).
* **Taken from the software**: the automatic rankings and identifiability penalties of datasets A and B
  (read from the exports), and the penalty-threshold sensitivity and correlation matrices, obtained by
  re-executing the software's own routines without the interface (`scripts/software_rerun/`).
* **Taken from the analysis package**: the automatic search on the ferri/ferrocyanide windows and on
  alternative windows, the log-weight term of the likelihood and the M7 parameters of dataset A, obtained
  with `scripts/package_rerun/` and archived in `results/`. The package re-implements the software's
  fitting, identifiability and ranking rules and reproduces the software rankings of datasets A and B;
  it is available from the corresponding author on request.

Figures produced by the scripts may differ slightly in layout with other fonts or Matplotlib versions.

## Licence

Scripts: MIT (`LICENSE`). Data, results and figures: CC BY 4.0 (`LICENSE-DATA`).

## Citation

Please cite this release (see `CITATION.cff`) and, when available, the article that describes the
ElectroCore Analyzer:

> A. Zarkasi, D. R. Santoso, A. Naba, Masruroh. ElectroCore Analyzer: supplementary data and analysis
> scripts, version 4.1.0. GitHub, 2026. https://github.com/zarkasi9191/electrocore-analyzer-data
