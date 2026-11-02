# Verification scripts (added in v3.1.0)

* `crosscheck.py` — refits the selected circuits of datasets A (M8) and B (M13) with impedance.py 1.7.1
  (CNLS, weights 1/|Z_exp|²) and applies its linear Kramers–Kronig test to the same exported spectra.
  Output: `results/crosscheck_impedance_py.csv`. Requires `pip install impedance==1.7.1`.
  (impedance.py 1.7.1 under NumPy ≥ 2 needs `numpy` in the evaluation namespace of `linKK`; the script adds it.)
* `sim_signature.py` — known-answer simulation: synthetic spectra of the two built networks with white
  proportional noise (relative standard deviation 0.03 % and 0.3 % for each of the real and imaginary parts) or with the same noise plus the structured deviation of the analyzer
  (relative residual of each measured spectrum about its fit by the built circuit); 50 spectra per condition;
  candidates M1–M15 ranked by the lowest χ²ν, AIC, AICc, BIC, penalized AIC without tiers and the tiered rule.
  Output: `results/sim_signature.csv` (one row per spectrum).
  Requires the Python re-implementation of the ElectroCore selection rules (`electrocore-eis`), available from
  the corresponding author on request: `ELECTROCORE_EIS=<path> python scripts/verification/sim_signature.py 50`.
