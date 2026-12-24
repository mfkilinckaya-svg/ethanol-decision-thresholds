"""Run the analysis in order. Only aggregated tables are zipped for sharing."""
import subprocess, sys, zipfile
from pathlib import Path
BASE = Path(__file__).resolve().parent
ORDER = ["01_precision_model","02_bias_model","03_matrix_conversion","04_empirical_simulation",
 "05_decision_rules","06_uncertainty_models","07_quality_control","08_sensitivity_analysis",
 "08b_quadrature_refinement","08c_censoring_analysis","08d_monte_carlo_convergence",
 "08e_low_cv_correction","08e_low_cv_corrected_run","09a_source_decomposition",
 "09b_population_decomposition","09c_offset_neutral_strategies","09d_final_validation",
 "10_one_sided_guard_band","11_module_precision_audit","12_additional_sensitivity"]
out = BASE / "results"; out.mkdir(exist_ok=True)
for name in ORDER[ORDER.index(sys.argv[1]) if len(sys.argv)>1 else 0:]:
    print("Running", name, flush=True)
    with (out / f"log_{name}.txt").open("w") as log:
        r = subprocess.run([sys.executable, str(BASE/"scripts"/f"{name}.py")], stdout=log, stderr=subprocess.STDOUT)
    if r.returncode:
        sys.exit(f"{name} failed; see results/log_{name}.txt (do not share the log without checking it)")
with zipfile.ZipFile(out / "aggregated_tables.zip", "w") as z:
    for f in sorted((out / "tables").glob("*.csv")):
        z.write(f, f.name)
print("Done:", out / "aggregated_tables.zip")
