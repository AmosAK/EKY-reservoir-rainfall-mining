"""Run the full analysis: inputs -> results/*.csv -> figures/*.png (about 3 minutes)."""
import os
import subprocess
import sys

here = os.path.dirname(os.path.abspath(__file__))
for s in ["00_get_inputs.py", "01_reservoir_summary.py", "02_mixed_models.py", "03_storm_recovery.py",
          "04_trends.py", "05_robustness.py", "06_figures.py", "07_active_mining.py", "08_landcover.py", "09_coauthor_checks.py", "10_other_sources.py", "11_rain_landcover.py"]:
    print(f"\n===== {s} =====", flush=True)
    subprocess.run([sys.executable, s], cwd=os.path.join(here, "scripts"), check=True)
