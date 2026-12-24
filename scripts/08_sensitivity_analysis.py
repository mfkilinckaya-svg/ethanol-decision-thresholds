import csv
import math
from pathlib import Path
import numpy as np
from numpy.polynomial.hermite import hermgauss

BASE = Path(__file__).resolve().parents[1]
OUT = BASE / "results/tables"

FACTOR = 0.0374
MOLAR = 0.04608
THRESHOLDS = [20/105.5, 50/105.5, 100/105.5, 120/105.5]

with (OUT/"precision_at_thresholds.csv").open() as f:
    rows = list(csv.DictReader(f))

c1 = float(rows[0]["serum_mmol_L"])
c2 = float(rows[-1]["serum_mmol_L"])
s1 = float(rows[0]["sd_mmol_L"])
s2 = float(rows[-1]["sd_mmol_L"])

b2 = (s2*s2-s1*s1)/(c2*c2-c1*c1)
a2 = s1*s1-b2*c1*c1

assert a2 >= 0 and b2 >= 0

def load_numeric(name):
    values = []

    with (BASE/name).open() as f:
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

datasets = [
    ("MIMIC_numeric", mimic/4.608*FACTOR),
    ("FARS_all_numeric", fars/105.5),
    ("FARS_positive", fars[fars>0]/105.5)
]

# Fixed empirical starting concentrations
datasets = [
    (name,*np.unique(x,return_counts=True))
    for name,x in datasets
]

base = {
    "ratio_mean":1.14,
    "ratio_sd":0.041,
    "density":1.055,
    "u_cal":0.0227,
    "bias":-0.027625,
    "low_cv":None
}

changes = {
    "baseline":{},
    "ratio_mean_1.10":{"ratio_mean":1.10},
    "ratio_mean_1.15":{"ratio_mean":1.15},
    "ratio_mean_1.20":{"ratio_mean":1.20},
    "ratio_sd_0.02":{"ratio_sd":0.02},
    "ratio_sd_0.06":{"ratio_sd":0.06},
    "density_1.050":{"density":1.050},
    "density_1.060":{"density":1.060},
    "cal_excluded":{"u_cal":0},
    "bias_zero":{"bias":0},
    "bias_2025_2026":{"bias":-0.01205},
    "bias_max_negative":{"bias":-0.0443},
    "bias_positive_stress":{"bias":0.05},
    "low_cv_3.8pct":{"low_cv":0.038},
    "low_cv_5pct":{"low_cv":0.05}
}

def cdf(x):
    x = np.asarray(x)
    return np.fromiter(
        (0.5*math.erfc(-v/math.sqrt(2))
         for v in x.flat),
        dtype=float,
        count=x.size
    ).reshape(x.shape)

def cutoff(t):
    q = max(t/FACTOR,2.2)
    return math.ceil(q*10-1e-10)/10-0.05

def integrate(x, counts, t, p, order):

    nodes,weights = hermgauss(order)

    ratios = (
        p["ratio_mean"]
        +math.sqrt(2)*p["ratio_sd"]*nodes
    )

    weights = weights/math.sqrt(math.pi)

    assert np.all(ratios>0)

    serum = (
        x[:,None]*p["density"]
        *ratios[None,:]/MOLAR
    )

    analytical_sd = np.sqrt(
        a2+b2*serum**2
    )

    if p["low_cv"] is not None and t==20/105.5:
        analytical_sd = np.where(
            serum<c1,
            serum*p["low_cv"],
            analytical_sd
        )

    mu = serum*(1+p["bias"])

    # Exact marginalization over normal
    # multiplicative calibration uncertainty.
    total_sd = np.sqrt(
        analytical_sd**2
        +(mu*p["u_cal"])**2
    )

    d = mu-cutoff(t)

    z = np.divide(
        d,total_sd,
        out=np.zeros_like(d),
        where=total_sd>0
    )

    p_above = np.where(
        total_sd>0,
        cdf(z),
        (d>=0).astype(float)
    ) @ weights

    p_above = np.clip(p_above,0,1)

    truth = x>=t

    fp = np.where(truth,0,p_above)
    fn = np.where(truth,1-p_above,0)

    groups = {
        "all":np.ones(len(x),dtype=bool),
        "near5":np.abs(x-t)<=0.05*t + 1e-12,
        "near10":np.abs(x-t)<=0.10*t + 1e-12
    }

    results = []

    for group,mask in groups.items():

        w = counts[mask]
        n = w.sum()

        if n==0:
            continue

        fpr = 100*np.sum(w*fp[mask])/n
        fnr = 100*np.sum(w*fn[mask])/n

        results.append(
            (group,int(n),fpr,fnr,fpr+fnr)
        )

    return results

output = OUT/"sensitivity_analysis.csv"

print("ETHANOL-MC V0.8")
print("="*65)

with output.open("w",newline="") as f:

    writer = csv.writer(f)

    writer.writerow([
        "dataset","scenario",
        "quadrature_order",
        "threshold_g_kg","subgroup",
        "n_records","fp_pct",
        "fn_pct","discordance_pct"
    ])

    for name,x,counts in datasets:

        print(
            "\nDATASET:",name,
            "N =",counts.sum(),
            flush=True
        )

        for scenario,change in changes.items():

            p = {**base,**change}

            for t in THRESHOLDS:

                for order in [40,80]:

                    results = integrate(
                        x,counts,t,p,order
                    )

                    for group,n,fp,fn,risk in results:

                        writer.writerow([
                            name,scenario,order,t,
                            group,n,fp,fn,risk
                        ])

                        if (
                            order==80
                            and group=="all"
                            and t in [20/105.5,120/105.5]
                        ):
                            print(
                                f"{scenario:24s} | "
                                f"T={t:.2f} | "
                                f"Risk={risk:.4f}%",
                                flush=True
                            )

# Numerical integration convergence
pairs = {}

with output.open() as f:

    for r in csv.DictReader(f):

        key = (
            r["dataset"],r["scenario"],
            r["threshold_g_kg"],r["subgroup"]
        )

        pairs.setdefault(key,{})[
            int(r["quadrature_order"])
        ] = float(r["discordance_pct"])

diffs = [
    abs(v[80]-v[40])
    for v in pairs.values()
]

print("\nQUADRATURE CONVERGENCE")
print("Scenarios checked:",len(diffs))
print(
    "Maximum difference (percentage points):",
    round(max(diffs),8)
)

print("\nSENSITIVITY ANALYSIS COMPLETED")
print("Output:",output)

