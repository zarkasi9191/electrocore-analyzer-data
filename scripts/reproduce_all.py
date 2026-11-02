"""Regenerate everything in this release that can be computed without the ElectroCore software:
processed CSV files, Kramers-Kronig sensitivity tables, the reproduced-number report and the figures."""
import runpy
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
for script in ["export_csv.py", "kk_sensitivity.py", "ranking_ablation.py", "reproduce_numbers.py", "plot_passive_networks.py",
               "plot_model_selection.py", "plot_ferri_ferrocyanide.py", "plot_interface.py"]:
    print(f"\n=== {script}")
    runpy.run_path(str(HERE / script), run_name="__main__")
