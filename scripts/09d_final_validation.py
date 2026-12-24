import csv
import math
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "results/tables"

with (OUT/"offset_neutral_strategies.csv").open() as f:
    rows = list(csv.DictReader(f))

groups = {}
issues = []

for r in rows:

    key = tuple(r[k] for k in [
        "dataset",
        "model",
        "threshold_g_kg",
        "subgroup",
        "strategy"
    ])

    nr = int(r["n_replicates"])

    group = groups.setdefault(key, {})

    if nr in group:
        issues.append(("Duplicate key", key, nr))

    group[nr] = r

    fp = float(r["fp_pct"])
    fn = float(r["fn_pct"])
    error = float(r["error_pct"])
    grey = float(r["indeterminate_pct"])
    correct = float(r["correct_pct"])

    if abs(fp+fn-error)>1e-8:
        issues.append(("FP + FN",key,nr))

    if abs(error+grey+correct-100)>1e-8:
        issues.append(("Outcome sum",key,nr))

    for metric in [
        "fp_pct",
        "fn_pct",
        "error_pct",
        "indeterminate_pct",
        "correct_pct",
        "extra_measurements_pct"
    ]:
        value = float(r[metric])
        if not math.isfinite(value) or not (
            -1e-10 <= value <= 100+1e-10
        ):
            issues.append(("Invalid metric",key,nr,metric))

assert len(groups) == 504
assert len(rows) == 1512

comparisons = []

for key,g in groups.items():

    if set(g) != {200,500,1000}:
        issues.append(("Missing checkpoint",key))
        continue

    e200 = float(g[200]["error_pct"])
    e500 = float(g[500]["error_pct"])
    e1000 = float(g[1000]["error_pct"])

    r500 = float(
        g[500]["error_reduction_vs_single_pp"]
    )

    r1000 = float(
        g[1000]["error_reduction_vs_single_pp"]
    )

    se1000 = float(
        g[1000]["paired_reduction_mcse_pp"]
    )

    comparisons.append({
        "key":key,
        "diff_200":abs(e200-e1000),
        "diff_500":abs(e500-e1000),
        "reduction_diff_500":
            abs(r500-r1000),
        "reduction":r1000,
        "paired_se":se1000
    })

print("ETHANOL-MC V0.9d")
print("="*70)

print("CSV rows:",len(rows))
print("Strategy combinations:",len(groups))
print("Structural issues:",len(issues))

print("\nCONVERGENCE SUMMARY")

print(
    "Max error difference 200 vs 1000:",
    max(r["diff_200"] for r in comparisons),
    "pp"
)

print(
    "Max error difference 500 vs 1000:",
    max(r["diff_500"] for r in comparisons),
    "pp"
)

print(
    "Max paired reduction difference 500 vs 1000:",
    max(
        r["reduction_diff_500"]
        for r in comparisons
    ),
    "pp"
)

print("\nLARGEST 500 vs 1000 DIFFERENCES")

for r in sorted(
    comparisons,
    key=lambda r:r["diff_500"],
    reverse=True
)[:10]:

    print(
        r["key"],
        "| Difference:",
        round(r["diff_500"],6),
        "pp"
    )

print("\nDUPLICATE MEASUREMENT - PAIRED AUDIT")

for r in comparisons:

    dataset,model,t,subgroup,strategy = r["key"]

    if (
        subgroup!="all"
        or strategy not in [
            "S1_duplicate",
            "S2_selective_duplicate"
        ]
    ):
        continue

    reduction = r["reduction"]
    se = r["paired_se"]

    print(
        dataset,model,
        "T="+t,strategy,
        "| Reduction:",round(reduction,6),
        "| MCSE:",round(se,6),
        "| MC interval:",
        (
            round(reduction-1.96*se,6),
            round(reduction+1.96*se,6)
        )
    )

print("\nSELECTIVE VS UNIVERSAL DUPLICATION")

max_gap = 0.0

for key,g in groups.items():

    if key[-1] != "S1_duplicate":
        continue

    other = groups[
        key[:-1]+("S2_selective_duplicate",)
    ]

    gap = abs(
        float(g[1000]["error_pct"])
        -float(other[1000]["error_pct"])
    )

    max_gap = max(max_gap,gap)

print("Maximum error difference:",max_gap,"pp")

print("\nSTRUCTURAL VALIDATION:",
      "PASS" if not issues else "REVIEW")

for issue in issues[:20]:
    print(issue)

print("\nFINAL AUDIT COMPLETED")
