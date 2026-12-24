import csv
import math
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
OUT = BASE / "results/tables"

issues = []
checks = 0
TOL = 1e-7

def check(condition, message):
    global checks
    checks += 1
    if not condition:
        issues.append(message)

def load(name):
    with (OUT/name).open() as f:
        return list(csv.DictReader(f))

def num(r,key):
    return float(r[key] or 0)

specs = {
    "precision_at_thresholds.csv": (
        4, ["threshold_g_kg"]
    ),
    "precision_misclassification.csv": (
        132, ["model","threshold_g_kg",
              "relative_offset_pct"]
    ),
    "bias_misclassification.csv": (
        176, ["scenario","threshold_g_kg",
              "relative_offset_pct"]
    ),
    "matrix_misclassification.csv": (
        308, ["scenario","threshold_g_kg",
              "relative_offset_pct"]
    ),
    "empirical_misclassification.csv": (
        784, ["dataset","scenario",
              "threshold_g_kg","subgroup"]
    ),
    "decision_strategy_results.csv": (
        1008, ["dataset","bias_model",
               "independent_variance_fraction",
               "threshold_g_kg","subgroup",
               "strategy"]
    ),
    "eqa_uncertainty_summary.csv": (
        2, ["period"]
    ),
    "uncertainty_models.csv": (
        32, ["eqa_period","model",
             "threshold_g_kg"]
    )
}

print("ETHANOL-MC QUALITY CONTROL")
print("="*65)

for name,(expected,keys) in specs.items():

    rows = load(name)
    before = len(issues)

    check(
        len(rows)==expected,
        f"{name}: incorrect row count"
    )

    unique = {
        tuple(r[k] for k in keys)
        for r in rows
    }

    check(
        len(unique)==len(rows),
        f"{name}: duplicate scenarios"
    )

    for i,r in enumerate(rows,2):

        tag = f"{name}, line {i}"

        if "discordance_pct" in r:

            if "false_positive_pct_all" in r:
                fp = num(r,"false_positive_pct_all")
                fn = num(r,"false_negative_pct_all")
            else:
                fp = num(r,"false_positive_pct")
                fn = num(r,"false_negative_pct")

            risk = num(r,"discordance_pct")

            check(
                abs(fp+fn-risk)<TOL,
                tag+": FP+FN mismatch"
            )

            check(
                all(0<=x<=100+TOL
                    for x in [fp,fn,risk]),
                tag+": invalid probability"
            )

        if "misclassification_pct" in r:

            fp = num(r,"false_positive_pct")
            fn = num(r,"false_negative_pct")
            risk = num(r,"misclassification_pct")
            gray = num(r,"indeterminate_pct")
            correct = num(r,"correct_definitive_pct")
            extra = num(r,"additional_measurements_pct")

            check(
                abs(fp+fn-risk)<TOL,
                tag+": decision risk mismatch"
            )

            check(
                abs(risk+gray+correct-100)<TOL,
                tag+": decision percentages mismatch"
            )

            check(
                all(0<=x<=100+TOL for x in
                    [fp,fn,risk,gray,correct,extra]),
                tag+": invalid decision percentage"
            )

            if gray<100:
                expected_risk = 100*risk/(100-gray)

                check(
                    abs(
                        expected_risk-
                        num(r,"error_among_definitive_pct")
                    )<TOL,
                    tag+": definitive error mismatch"
                )

        if "expanded_analytical_mu_pct" in r:

            uc = math.sqrt(
                num(r,"u_rw_pct")**2
                +num(r,"u_cal_included_pct")**2
                +num(r,"rms_peer_deviation_included_pct")**2
                +num(r,"u_cref_included_pct")**2
            )

            expected_u = 2*uc

            check(
                abs(
                    expected_u-
                    num(r,"expanded_analytical_mu_pct")
                )<TOL,
                tag+": analytical MU mismatch"
            )

            matrix_u = 2*math.sqrt(
                uc**2+num(r,"matrix_cv_pct")**2
            )

            check(
                abs(
                    matrix_u-
                    num(r,"expanded_with_matrix_pct")
                )<TOL,
                tag+": matrix MU mismatch"
            )

    status = "PASS" if len(issues)==before else "FAIL"

    print(
        f"{name:38s} | "
        f"N={len(rows):5d} | {status}"
    )

print("\nTOTAL CHECKS:",checks)
print("TOTAL ISSUES:",len(issues))

report = OUT/"quality_control_report.txt"

with report.open("w") as f:
    f.write(f"TOTAL CHECKS: {checks}\n")
    f.write(f"TOTAL ISSUES: {len(issues)}\n")
    for issue in issues:
        f.write(issue+"\n")

if issues:
    print("\nFIRST ISSUES:")
    for issue in issues[:20]:
        print(issue)
else:
    print("\nALL IMPLEMENTED CHECKS PASSED")

print("Report:",report)

