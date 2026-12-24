import csv
import math
from pathlib import Path
from collections import Counter
import numpy as np
from numpy.polynomial.hermite import hermgauss
from numpy.polynomial.legendre import leggauss

BASE = Path(__file__).resolve().parents[1]
OUT = BASE / "results/tables"

FACTOR = 0.0374
MOLAR = 0.04608
DENSITY = 1.055
R_MEAN = 1.14
R_SD = 0.041
U_CAL = 0.0227

THRESHOLDS = [20/105.5, 50/105.5, 100/105.5, 120/105.5]

with (OUT/"precision_at_thresholds.csv").open() as f:
    pr = list(csv.DictReader(f))

c1 = float(pr[0]["serum_mmol_L"])
c2 = float(pr[-1]["serum_mmol_L"])
s1 = float(pr[0]["sd_mmol_L"])
s2 = float(pr[-1]["sd_mmol_L"])

b2 = (s2*s2-s1*s1)/(c2*c2-c1*c1)
a2 = s1*s1-b2*c1*c1

with (
    BASE/"data/MIMIC_IV/ethanol_clean.csv"
).open() as f:
    rows = list(csv.DictReader(f))

first = {}

for r in rows:

    key = r["subject_id"]
    order = (
        r["charttime"],
        int(r["labevent_id"])
    )

    if key not in first or order < first[key][0]:
        first[key] = (order,r)

first_rows = [v[1] for v in first.values()]

datasets = [
    ("MIMIC_all_records",rows),
    ("MIMIC_first_per_patient",first_rows)
]

nodes,weights = hermgauss(80)

ratios = R_MEAN+math.sqrt(2)*R_SD*nodes
weights = weights/math.sqrt(math.pi)

assert np.all(ratios>0)

unodes,uweights = leggauss(64)

uniform_values = 5*(unodes+1)
uniform_weights = uweights/2

def cdf(x):
    return np.fromiter(
        (0.5*math.erfc(-v/math.sqrt(2))
         for v in x.flat),
        dtype=float,
        count=x.size
    ).reshape(x.shape)

def risk_components(values,t,bias):

    values = np.asarray(values,dtype=float)

    # Fixed operational BAC starting distribution
    truth_bac = values/4.608*FACTOR

    serum = (
        truth_bac[:,None]*DENSITY
        *ratios[None,:]/MOLAR
    )

    mu = serum*(1+bias)

    sigma = np.sqrt(
        a2+b2*serum**2+(mu*U_CAL)**2
    )

    cutoff = (
        math.ceil(t/FACTOR*10-1e-10)/10
        -0.05
    )

    above = cdf((mu-cutoff)/sigma) @ weights
    above = np.clip(above,0,1)

    truth = truth_bac>=t

    fp = np.where(truth,0,above)
    fn = np.where(truth,1-above,0)

    return fp,fn

output = OUT/"censoring_sensitivity.csv"

print("ETHANOL-MC V0.8c")
print("="*65)

with output.open("w",newline="") as f:

    w = csv.writer(f)

    w.writerow([
        "dataset","bias_model","scenario",
        "threshold_g_kg","n_numeric",
        "n_censored_included","n_total",
        "false_positive_pct",
        "false_negative_pct",
        "discordance_pct",
        "expected_misclassifications"
    ])

    for name,data in datasets:

        categories = Counter(
            r["result_type"] for r in data
        )

        numeric = np.array([
            float(r["ethanol_mg_dL"])
            for r in data
            if r["result_type"]=="numeric"
        ])

        n_numeric = len(numeric)
        n_censored = (
            categories["probable_negative"]
            +categories["negative_censored"]
        )

        assert n_numeric+n_censored==len(data)

        values,counts = np.unique(
            numeric,return_counts=True
        )

        print("\nDATASET:",name)
        print("Categories:",dict(categories))

        for bias_name,bias in [
            ("E3_no_bias",0.0),
            ("E4_EQA_mean",-0.027625)
        ]:

            for t in THRESHOLDS:

                fp,fn = risk_components(
                    values,t,bias
                )

                fp_numeric = float(fp@counts)
                fn_numeric = float(fn@counts)

                scenarios = [
                    ("C0_numeric_only",[],[],0),
                    ("C1_zero",[0.0],[1.0],n_censored),
                    ("C2_uniform_0_10",
                     uniform_values,
                     uniform_weights,
                     n_censored),
                    ("C3_upper_10",
                     [10.0],[1.0],n_censored)
                ]

                for label,x,wx,nc in scenarios:

                    fp_total = fp_numeric
                    fn_total = fn_numeric

                    if nc:

                        cfp,cfn = risk_components(
                            x,t,bias
                        )

                        fp_total += nc*float(cfp@wx)
                        fn_total += nc*float(cfn@wx)

                    n = n_numeric+nc

                    expected = fp_total+fn_total
                    risk = 100*expected/n

                    w.writerow([
                        name,bias_name,label,t,
                        n_numeric,nc,n,
                        100*fp_total/n,
                        100*fn_total/n,
                        risk,expected
                    ])

                    if bias_name=="E4_EQA_mean":

                        print(
                            f"{label:22s} | "
                            f"T={t:.2f} | "
                            f"N={n} | "
                            f"Risk={risk:.6f}% | "
                            f"Expected={expected:.3f}"
                        )

print("\nCENSORING SENSITIVITY COMPLETED")
print("Output:",output)

