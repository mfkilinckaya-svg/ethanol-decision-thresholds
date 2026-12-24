import csv
import math
from pathlib import Path
import numpy as np

BASE = Path(__file__).resolve().parents[1]
OUT = BASE / "results/tables"

# Read actual low-level IQC results
iqc_path = BASE / "data/Hjelset/IQC_lot_statistics.csv"

with iqc_path.open(encoding="utf-8-sig") as f:
    iqc = list(csv.DictReader(f))

low = [
    r for r in iqc
    if r["instrument"].strip().upper() == "ALL"
    and r["selection"].strip().lower() == "accepted"
    and r["control"].strip().upper() == "AEC-N"
]

assert low, "No accepted low-level IQC rows found"

n = sum(int(r["n"]) for r in low)

low_iqc_mean = sum(
    int(r["n"]) * float(r["mean"])
    for r in low
) / n

print("ETHANOL-MC V0.8e")
print("=" * 65)

print("LOW IQC PARAMETERS")
print("Number of control lots:", len(low))
print("Accepted IQC results:", n)
print("Actual low IQC mean:", low_iqc_mean, "mmol/L")

# Load previous refinement script without
# overwriting the original.
source = (
    BASE / "scripts/08b_quadrature_refinement.py"
).read_text()

old_line = """        c1,scale,"""
new_line = f"""        {low_iqc_mean!r},scale,"""

assert source.count(old_line) == 1, (
    "Expected transition-point line not found"
)

source = source.replace(
    old_line,
    new_line,
    1
)

source = source.replace(
    "sensitivity_low_cv_refined.csv",
    "sensitivity_low_cv_corrected.csv"
)

source = source.replace(
    "ETHANOL-MC V0.8b",
    "ETHANOL-MC V0.8e - CORRECTED LOW CV"
)

corrected_script = (
    BASE / "scripts/08e_low_cv_corrected_run.py"
)

corrected_script.write_text(source)

print("\nCORRECTION")
print("Previous transition: 5.3476 mmol/L")
print("Corrected transition:", low_iqc_mean)
print("Primary precision model: unchanged")
print("Original result files: preserved")

print("\nRUNNING CORRECTED ANALYSIS\n")

exec(
    compile(
        source,
        str(corrected_script),
        "exec"
    )
)

