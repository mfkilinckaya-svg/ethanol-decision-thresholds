import csv
import math
from pathlib import Path
from decimal import Decimal, ROUND_CEILING

import numpy as np
from numpy.polynomial.hermite import hermgauss

BASE = Path(__file__).resolve().parents[1]
OUT = BASE / "results/tables"

FACTOR = 0.0374
MOLAR = 0.04608
DENSITY = 1.055

R_MATCHED = MOLAR / (DENSITY * FACTOR)
R_SD = 0.041
U_CAL = 0.0227

THRESHOLDS = [20/105.5, 50/105.5, 100/105.5, 120/105.5]

MODELS = [
    ("B_offset_neutral", R_MATCHED, 0.0),
    ("D_combined_offsets", 1.14, -0.027625)
]

# Recover the established precision model.

with (OUT / "precision_at_thresholds.csv").open() as f:
    pr = list(csv.DictReader(f))

c1 = float(pr[0]["serum_mmol_L"])
c2 = float(pr[-1]["serum_mmol_L"])

s1 = float(pr[0]["sd_mmol_L"])
s2 = float(pr[-1]["sd_mmol_L"])

b2 = (s2*s2-s1*s1)/(c2*c2-c1*c1)
a2 = s1*s1-b2*c1*c1

assert a2 > 0 and b2 > 0

def load_numeric(path):

    values = []

    with (BASE / path).open() as f:

        for r in csv.DictReader(f):

            if r["result_type"] != "numeric":
                continue

            try:
                x = float(r["ethanol_mg_dL"])
            except (ValueError, TypeError):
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
assert np.sum(fars > 0) == 66374

DATASETS = [
    ("MIMIC_numeric", mimic/4.608*FACTOR),
    ("FARS_all_numeric", fars/105.5),
    ("FARS_positive", fars[fars>0]/105.5)
]

QUADRATURE = {}

for order in [40, 80]:

    nodes, weights = hermgauss(order)

    QUADRATURE[order] = (
        nodes,
        weights/math.sqrt(math.pi)
    )

def cdf(z):

    return np.fromiter(
        (
            0.5*math.erfc(-v/math.sqrt(2))
            for v in z.flat
        ),
        dtype=float,
        count=z.size
    ).reshape(z.shape)

def cutoff(limit):

    # Unrounded serum boundary equivalent to
    # reporting to one decimal mmol/L.

    d = (
        Decimal(str(limit))
        / Decimal(str(FACTOR))
        * Decimal("10")
    )

    return float(
        d.to_integral_value(
            rounding=ROUND_CEILING
        ) / Decimal("10")
        - Decimal("0.05")
    )

def decision_limits(t, ratio_mean):

    c = t / FACTOR

    analytical_cv = (
        math.sqrt(a2+b2*c*c)/c
    )

    relative_u = math.sqrt(
        analytical_cv**2
        + U_CAL**2
        + (R_SD/ratio_mean)**2
    )

    u = t * relative_u

    return [
        ("S0_conventional", t, t, 0.0),

        ("S5_symmetric_k2",
         t-2*u, t+2*u, 2.0),

        ("S7_upper_k1645",
         t, t+1.645*u, 1.645),

        ("S8_upper_k2",
         t, t+2*u, 2.0),

        ("S9_lower_k2",
         t-2*u, t, 2.0)
    ]

def probabilities(
    x, t, lower, upper, model, order
):

    _, ratio_mean, bias = model

    nodes, weights = QUADRATURE[order]

    ratio = (
        ratio_mean
        + math.sqrt(2)*R_SD*nodes
    )

    serum = (
        x[:, None]*DENSITY
        * ratio[None, :]/MOLAR
    )

    mu = serum*(1+bias)

    sd = np.sqrt(
        a2+b2*serum**2
        +(mu*U_CAL)**2
    )

    # All decision limits are above the
    # lower reporting limit of 2.2 mmol/L.

    assert lower > 2.2*FACTOR
    assert upper >= lower

    z_low = (cutoff(lower)-mu)/sd
    z_high = (cutoff(upper)-mu)/sd

    p_below = np.clip(
        cdf(z_low) @ weights, 0, 1
    )

    p_above = np.clip(
        cdf(-z_high) @ weights, 0, 1
    )

    p_grey = np.clip(
        1-p_below-p_above, 0, 1
    )

    truth = x >= t

    fp = np.where(truth, 0, p_above)

    fn = np.where(truth, p_below, 0)

    correct = np.where(
        truth, p_above, p_below
    )

    grey_below = np.where(
        truth, 0, p_grey
    )

    grey_above = np.where(
        truth, p_grey, 0
    )

    return np.column_stack([
        fp, fn, p_grey, correct,
        grey_below, grey_above
    ])

def weighted_metrics(p, counts):

    n = counts.sum()

    return 100*(counts @ p)/n

output = OUT / "one_sided_guard_band.csv"

summary = {}
max_qdiff = 0.0
max_sum_error = 0.0
n_checks = 0

print("ETHANOL-MC V1.0")
print("ONE-SIDED GUARD BAND")
print("="*70)

with output.open("w", newline="") as f:

    w = csv.writer(f)

    w.writerow([
        "dataset",
        "model",
        "threshold_g_kg",
        "subgroup",
        "strategy",
        "k",
        "lower_decision_limit_g_kg",
        "upper_decision_limit_g_kg",
        "n_records",
        "n_below_threshold",
        "n_at_or_above_threshold",
        "false_positive_pct",
        "false_negative_pct",
        "error_pct",
        "indeterminate_pct",
        "correct_pct",
        "indeterminate_true_below_pct",
        "indeterminate_true_above_pct",
        "conditional_fp_pct",
        "conditional_fn_pct",
        "error_among_definitive_pct",
        "quadrature_diff_pp"
    ])

    for dataset, values in DATASETS:

        print("\nDATASET:", dataset,
              "| N =", len(values), flush=True)

        x, counts = np.unique(
            values, return_counts=True
        )

        for model in MODELS:

            model_name, ratio_mean, bias = model

            print("Processing:", model_name,
                  flush=True)

            for t in THRESHOLDS:

                groups = {
                    "all": np.ones(
                        len(x), dtype=bool
                    ),
                    "near5": np.abs(x-t)<=0.05*t + 1e-12,
                    "near10": np.abs(x-t)<=0.10*t + 1e-12,
                    "near20": np.abs(x-t)<=0.20*t + 1e-12
                }

                for strategy, lo, hi, k in \
                    decision_limits(t, ratio_mean):

                    p40 = probabilities(
                        x,t,lo,hi,model,40
                    )

                    p80 = probabilities(
                        x,t,lo,hi,model,80
                    )

                    for group, mask in groups.items():

                        c = counts[mask]

                        n = int(c.sum())

                        if n == 0:
                            continue

                        below = int(
                            counts[
                                mask & (x<t)
                            ].sum()
                        )

                        above = n-below

                        m40 = weighted_metrics(
                            p40[mask], c
                        )

                        m80 = weighted_metrics(
                            p80[mask], c
                        )

                        fp,fn,grey,correct,gb,ga = m80

                        error = fp+fn

                        qdiff = float(
                            np.max(
                                np.abs(m80-m40)
                            )
                        )

                        sum_error = abs(
                            error+grey+correct-100
                        )

                        max_qdiff = max(
                            max_qdiff,qdiff
                        )

                        max_sum_error = max(
                            max_sum_error,sum_error
                        )

                        n_checks += 1

                        assert sum_error < 1e-8

                        assert abs(
                            gb+ga-grey
                        ) < 1e-8

                        conditional_fp = (
                            fp*n/below
                            if below
                            else float("nan")
                        )

                        conditional_fn = (
                            fn*n/above
                            if above
                            else float("nan")
                        )

                        definitive_error = (
                            100*error/(100-grey)
                            if grey < 100
                            else float("nan")
                        )

                        key = (
                            dataset,model_name,t,
                            group,strategy
                        )

                        summary[key] = (
                            fp,fn,error,grey,correct
                        )

                        w.writerow([
                            *key,k,lo,hi,
                            n,below,above,
                            fp,fn,error,grey,correct,
                            gb,ga,
                            conditional_fp,
                            conditional_fn,
                            definitive_error,
                            qdiff
                        ])

print("\nPRIMARY RESULTS")
print("="*70)

for dataset,_ in DATASETS:

    for t in [20/105.5,120/105.5]:

        for model_name,_,_ in MODELS:

            print(
                f"\n{dataset} | T={t:.2f} "
                f"| {model_name}"
            )

            for group in ["all","near5"]:

                print("SUBGROUP:",group)

                for strategy in [
                    "S0_conventional",
                    "S5_symmetric_k2",
                    "S7_upper_k1645",
                    "S8_upper_k2",
                    "S9_lower_k2"
                ]:

                    key = (
                        dataset,model_name,t,
                        group,strategy
                    )

                    fp,fn,err,grey,correct = summary[key]

                    print(
                        f"{strategy:22s} | "
                        f"FP={fp:7.4f}% | "
                        f"FN={fn:7.4f}% | "
                        f"Error={err:7.4f}% | "
                        f"Grey={grey:7.4f}% | "
                        f"Correct={correct:7.4f}%"
                    )

# Validation against module 09b.

reference = {}

with (
    OUT/"population_source_decomposition.csv"
).open() as f:

    for r in csv.DictReader(f):

        reference[
            (
                r["dataset"],
                r["scenario"],
                float(r["threshold_g_kg"]),
                r["subgroup"]
            )
        ] = (
            float(r["false_positive_pct"]),
            float(r["false_negative_pct"])
        )

baseline_diffs = []
direction_issues = []

for key,result in summary.items():

    dataset,model,t,group,strategy = key

    fp,fn,err,grey,correct = result

    base = summary[
        (dataset,model,t,group,
         "S0_conventional")
    ]

    if strategy == "S0_conventional":

        rfp,rfn = reference[
            (dataset,model,t,group)
        ]

        baseline_diffs.append(
            max(abs(fp-rfp),abs(fn-rfn))
        )

    if strategy in [
        "S7_upper_k1645",
        "S8_upper_k2"
    ]:

        # Upper guard must preserve FN
        # and cannot increase FP.

        if abs(fn-base[1])>1e-8:
            direction_issues.append(key)

        if fp>base[0]+1e-8:
            direction_issues.append(key)

    if strategy == "S9_lower_k2":

        # Lower guard must preserve FP
        # and cannot increase FN.

        if abs(fp-base[0])>1e-8:
            direction_issues.append(key)

        if fn>base[1]+1e-8:
            direction_issues.append(key)

    if strategy == "S5_symmetric_k2":

        if fp>base[0]+1e-8:
            direction_issues.append(key)

        if fn>base[1]+1e-8:
            direction_issues.append(key)

print("\nNUMERICAL VALIDATION")
print("="*70)

print("Scenarios checked:",n_checks)
print("Baseline comparisons:",len(baseline_diffs))

print(
    "Maximum baseline difference:",
    max(baseline_diffs),"pp"
)

print(
    "Maximum quadrature difference:",
    max_qdiff,"pp"
)

print(
    "Maximum outcome sum error:",
    max_sum_error,"pp"
)

print("Direction issues:",len(direction_issues))

status = (
    "PASS"
    if (
        n_checks == 480
        and len(baseline_diffs) == 96
        and max(baseline_diffs)<0.000001
        and max_qdiff<0.001
        and max_sum_error<1e-8
        and not direction_issues
    )
    else "REVIEW"
)

print("STATUS:",status)

for issue in direction_issues[:10]:
    print(issue)

print("\nONE-SIDED GUARD BAND COMPLETED")
print("Output:",output)

