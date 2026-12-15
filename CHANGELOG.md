# Changelog

The measured data in `data/raw/` are identical in all versions.

## 4.1.1 (unreleased)

Corrected
- README: the component values of the passive networks were measured with ElectroCore Analyzer itself,
  not with a HunStat2 potentiostat (HunStat2 is the open design from which the analogue circuit was
  adapted). Data, scripts and results are unchanged.

## 4.1.0 (2026-11-02)

First release in the repository `zarkasi9191/electrocore-analyzer-data`. Content identical to 3.1.0
(complete data, scripts and results); README and CITATION.cff point to this repository.

## 3.1.0 (2026-11-01)

Added
- `scripts/verification/crosscheck.py` and `results/crosscheck_impedance_py.csv`: independent cross-check of the
  fitted parameters and of the Kramers–Kronig statistic with impedance.py 1.7.1.
- `scripts/verification/sim_signature.py` and `results/sim_signature.csv`: known-answer simulation of the two
  passive networks with white noise and with the measured structured deviation of the analyzer (400 spectra).
- `scripts/verification/README.md`.
- `scripts/plot_manuscript_figures.py` and `figures/manuscript_style/`: the data figures in the style of the
  article (passive-network fits, decision path with correlation matrices, ferri/ferrocyanide validation,
  known-answer simulation).

The measured data and all previously released results are unchanged.

## 3.0.0 (2026-10-29)

Journal-independent release: titles, script names and labels no longer refer to a particular manuscript.

Changed
- Title: "ElectroCore Analyzer: supplementary data and analysis scripts".
- `reproduce_numbers.py`: each quantity is labelled with its topic instead of a manuscript location;
  output column `topic`. Results unchanged (138 quantities, all PASS).
- Figure scripts renamed and restyled (sans-serif lettering, panel letters only, 174 mm width):
  `plot_passive_networks.py`, `plot_model_selection.py` (raw and penalized AIC of all 15 candidates and
  the correlation matrices of M13 and M14), `plot_ferri_ferrocyanide.py`, `plot_interface.py`, with the
  common style in `plotstyle.py`. Figures are written as PNG (600 dpi), PDF and EPS.
- README, CITATION.cff and `.zenodo.json` rewritten without references to a journal.

## 2.0.0 (2026-10-25)

Added the Kramers-Kronig sensitivity analysis (`kk_sensitivity.py`, `results/kk_*.csv`,
`results/objective_windows.csv`), the noise estimator, runs test and objective window rule in `ecore_kk.py`,
the selection-criterion comparison (`ranking_ablation.py`), the archived ferri/ferrocyanide model search and
additional checks (`scripts/package_rerun/`), the interface screenshots, `LICENSE-DATA` and `.zenodo.json`.

## 1.0.1 (2026)

Initial public release of the data and reproduction scripts.
