import csv
import math
from pathlib import Path
import numpy as np
from numpy.polynomial.hermite import hermgauss

BASE = Path(__file__).resolve().parents[1]
OUT = BASE / "results/tables"

FACTOR = 0.0374
MOLAR = 0.04608
DENSITY = 1.055

R_MATCHED = MOLAR / (DENSITY * FACTOR)
R_PUBLISHED = 1.14
R_SD = 0.041

U_CAL = 0.0227
EQA_MEAN = -0.027625

THRESHOLDS = [20/105.5, 50/105.5, 100/105.5, 120/105.5]

with (OUT/"precision_at_thresholds.csv").open() as f:
    pr = list(csv.DictReader(f))

c1 = float(pr[0]["serum_mmol_L"])
c2 = float(pr[-1]["serum_mmol_L"])
s1 = float(pr[0]["sd_mmol_L"])
s2 = float(pr[-1]["sd_mmol_L"])

b2 = (s2*s2-s1*s1)/(c2*c2-c1*c1)
a2 = s1*s1-b2*c1*c1

assert a2 > 0 and b2 > 0

SCENARIOS = [
    ("P_precision_only",
     R_MATCHED,0,0,0),

    ("A_analytical",
     R_MATCHED,0,0,U_CAL),

    ("B_offset_neutral",
     R_MATCHED,R_SD,0,U_CAL),

    ("C_conversion_offset",
     R_PUBLISHED,R_SD,0,U_CAL),

    ("D_combined_offsets",
     R_PUBLISHED,R_SD,EQA_MEAN,U_CAL),

    ("E_EQA_offset_only",
     R_MATCHED,R_SD,EQA_MEAN,U_CAL),

    ("D_no_calibrator",
     R_PUBLISHED,R_SD,EQA_MEAN,0),

    ("D_EQA_2025_2026",
     R_PUBLISHED,R_SD,-0.01205,U_CAL),

    ("D_EQA_max_negative",
     R_PUBLISHED,R_SD,-0.0443,U_CAL),

    ("D_EQA_positive_5pct",
     R_PUBLISHED,R_SD,0.05,U_CAL)
]

def load_numeric(path):

    values = []

    with (BASE/path).open() as f:

        for r in csv.DictReader(f):

            if r["result_type"] != "numeric":
                continue

            try:
                x = float(r["ethanol_mg_dL"])
            except (ValueError,TypeError):
                continue

            if math.isfinite(x) and x >= 0:
                values.append(x)

    return np.asarray(values)

mimic = load_numeric(
    "data/MIMIC_IV/ethanol_numeric_only.csv"
)

fars = load_numeric(
    "data/FARS/fars_ethanol_clean.csv"
)

assert len(mimic) == 19919
assert len(fars) == 195933
assert np.sum(fars>0) == 66374

DATASETS = [
    ("MIMIC_numeric",
     mimic/4.608*FACTOR),

    ("FARS_all_numeric",
     fars/105.5),

    ("FARS_positive",
     fars[fars>0]/105.5)
]

QUADRATURE = {}

for order in [40,80]:

    nodes,weights = hermgauss(order)

    QUADRATURE[order] = (
        nodes,weights/math.sqrt(math.pi)
    )

def cdf(x):

    return np.fromiter(
        (0.5*math.erfc(-v/math.sqrt(2))
         for v in x.flat),
        dtype=float,
        count=x.size
    ).reshape(x.shape)

def cutoff(t):

    return (
        math.ceil(t/FACTOR*10-1e-10)
        /10-0.05
    )

def risks(x,t,scenario,order):

    _,rm,rs,bias,ucal = scenario

    nodes,weights = QUADRATURE[order]

    ratio = (
        rm+math.sqrt(2)*rs*nodes
    )

    serum = (
        x[:,None]*DENSITY
        *ratio[None,:]/MOLAR
    )

    mu = serum*(1+bias)

    sd = np.sqrt(
        a2+b2*serum**2
        +(mu*ucal)**2
    )

    z = (mu-cutoff(t))/sd

    # Calculate both tails directly to
    # avoid cancellation in rare events.

    p_positive = np.clip(
        cdf(z)@weights,0,1
    )

    p_negative = np.clip(
        cdf(-z)@weights,0,1
    )

    truth_positive = x>=t

    fp = np.where(
        truth_positive,0,p_positive
    )

    fn = np.where(
        truth_positive,p_negative,0
    )

    return fp,fn

output = OUT/"population_source_decomposition.csv"

summary = {}
max_diff = 0.0
n_checks = 0

print("ETHANOL-MC V0.9b")
print("="*70)

with output.open("w",newline="") as f:

    w = csv.writer(f)

    w.writerow([
        "dataset",
        "scenario",
        "threshold_g_kg",
        "subgroup",
        "n_records",
        "n_below_threshold",
        "n_at_or_above_threshold",
        "false_positive_pct",
        "false_negative_pct",
        "discordance_pct",
        "conditional_fp_pct",
        "conditional_fn_pct",
        "expected_false_positives",
        "expected_false_negatives",
        "net_directional_error_pp",
        "quadrature_diff_pp"
    ])

    for name,values in DATASETS:

        print(
            "\nDATASET:",name,
            "| N =",len(values),
            flush=True
        )

        x,counts = np.unique(
            values,return_counts=True
        )

        for scenario in SCENARIOS:

            label = scenario[0]

            print(
                "Processing:",label,
                flush=True
            )

            for t in THRESHOLDS:

                fp40,fn40 = risks(
                    x,t,scenario,40
                )

                fp80,fn80 = risks(
                    x,t,scenario,80
                )

                distance = np.abs(x-t)/t

                groups = {
                    "all":np.ones(
                        len(x),dtype=bool
                    ),
                    "near5":distance<=0.05 + 1e-9,
                    "near10":distance<=0.10 + 1e-9,
                    "near20":distance<=0.20 + 1e-9
                }

                for group,mask in groups.items():

                    c = counts[mask]
                    n = int(c.sum())

                    if n == 0:
                        continue

                    n_below = int(
                        counts[mask & (x<t)].sum()
                    )

                    n_above = int(
                        counts[mask & (x>=t)].sum()
                    )

                    exp_fp = float(
                        fp80[mask]@c
                    )

                    exp_fn = float(
                        fn80[mask]@c
                    )

                    fp_pct = 100*exp_fp/n
                    fn_pct = 100*exp_fn/n

                    risk80 = fp_pct+fn_pct

                    risk40 = 100*float(
                        (fp40[mask]+fn40[mask])@c
                    )/n

                    diff = abs(risk80-risk40)

                    max_diff = max(
                        max_diff,diff
                    )

                    n_checks += 1

                    conditional_fp = (
                        100*exp_fp/n_below
                        if n_below else float("nan")
                    )

                    conditional_fn = (
                        100*exp_fn/n_above
                        if n_above else float("nan")
                    )

                    assert 0 <= risk80 <= 100+1e-10
                    assert n_below+n_above == n

                    w.writerow([
                        name,label,t,group,
                        n,n_below,n_above,
                        fp_pct,fn_pct,risk80,
                        conditional_fp,
                        conditional_fn,
                        exp_fp,exp_fn,
                        fn_pct-fp_pct,
                        diff
                    ])

                    summary[
                        (name,label,t,group)
                    ] = (
                        n,fp_pct,fn_pct,risk80
                    )

print("\nPRIMARY RESULTS")
print("="*70)

for name,_ in DATASETS:

    for t in THRESHOLDS:

        print(
            f"\n{name} | T={t:.2f} g/kg"
        )

        for scenario in SCENARIOS[:6]:

            label = scenario[0]

            for group in ["all","near5"]:

                n,fp,fn,risk = summary[
                    (name,label,t,group)
                ]

                print(
                    f"{label:25s} | "
                    f"{group:5s} | "
                    f"N={n:6d} | "
                    f"FP={fp:7.4f}% | "
                    f"FN={fn:7.4f}% | "
                    f"Total={risk:7.4f}%"
                )

# Compare the combined-offset model against
# the previous fixed-reference baseline.

reference = {}

with (OUT/"sensitivity_analysis.csv").open() as f:

    for r in csv.DictReader(f):

        if (
            r["scenario"]=="baseline"
            and int(r["quadrature_order"])==80
        ):

            reference[
                (
                    r["dataset"],
                    float(r["threshold_g_kg"]),
                    r["subgroup"]
                )
            ] = float(r["discordance_pct"])

baseline_diffs = []

for key,ref in reference.items():

    name,t,group = key

    new_key = (
        name,"D_combined_offsets",t,group
    )

    if new_key in summary:

        risk = summary[new_key][3]

        baseline_diffs.append(
            abs(risk-ref)
        )

print("\nNUMERICAL VALIDATION")
print("="*70)

print("Scenarios checked:",n_checks)

print(
    "Maximum quadrature difference:",
    max_diff,"pp"
)

print(
    "Previous baseline comparisons:",
    len(baseline_diffs)
)

print(
    "Maximum baseline difference:",
    max(baseline_diffs)
    if baseline_diffs else "NOT CHECKED"
)

status = (
    "PASS"
    if (
        max_diff < 0.001
        and len(baseline_diffs) == 36
        and max(baseline_diffs) < 0.001
    )
    else "REVIEW"
)

print("STATUS:",status)

print("\nPOPULATION DECOMPOSITION COMPLETED")
print("Output:",output)

