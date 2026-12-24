import csv
import math
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss

BASE = Path(__file__).resolve().parents[1]
OUT = BASE / "results/tables"

FACTOR = 0.0374
MOLAR = 0.04608
DENSITY = 1.055
R_MEAN = 1.14
R_SD = 0.041
U_CAL = 0.0227
BIAS = -0.027625
T = 20/105.5

with (OUT/"precision_at_thresholds.csv").open() as f:
    rows = list(csv.DictReader(f))

c1 = float(rows[0]["serum_mmol_L"])
c2 = float(rows[-1]["serum_mmol_L"])
s1 = float(rows[0]["sd_mmol_L"])
s2 = float(rows[-1]["sd_mmol_L"])

b2 = (s2*s2-s1*s1)/(c2*c2-c1*c1)
a2 = s1*s1-b2*c1*c1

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

def cdf(x):
    return np.fromiter(
        (0.5*math.erfc(-v/math.sqrt(2))
         for v in x.flat),
        dtype=float,
        count=x.size
    ).reshape(x.shape)

limit = math.ceil(T/FACTOR*10-1e-10)/10-0.05

def integrate(x, cv, order):

    nodes, weights = leggauss(order)

    scale = x*DENSITY/MOLAR

    # Split integration at the SD transition.
    ratio_split = np.divide(
        11.222164383561644,scale,
        out=np.full_like(scale,np.inf),
        where=scale>0
    )

    split = np.clip(
        (ratio_split-R_MEAN)/R_SD,
        -10,10
    )

    result = np.zeros(len(x))

    intervals = [
        (np.full(len(x),-10.0),split,True),
        (split,np.full(len(x),10.0),False)
    ]

    for lo,hi,low_region in intervals:

        half = (hi-lo)/2
        mid = (hi+lo)/2

        z = (
            mid[:,None]
            +half[:,None]*nodes[None,:]
        )

        ratio = R_MEAN+R_SD*z
        serum = scale[:,None]*ratio

        if low_region:
            sd = serum*cv
        else:
            sd = np.sqrt(a2+b2*serum**2)

        mu = serum*(1+BIAS)

        total_sd = np.sqrt(
            sd**2+(mu*U_CAL)**2
        )

        d = mu-limit

        standardized = np.divide(
            d,total_sd,
            out=np.zeros_like(d),
            where=total_sd>0
        )

        p = np.where(
            total_sd>0,
            cdf(standardized),
            (d>=0).astype(float)
        )

        normal_density = (
            np.exp(-z*z/2)
            /math.sqrt(2*math.pi)
        )

        result += (
            half*((p*normal_density)@weights)
        )

    return np.clip(result,0,1)

output = OUT/"sensitivity_low_cv_corrected.csv"

diffs = []

print("ETHANOL-MC V0.8e - CORRECTED LOW CV")
print("="*65)

with output.open("w",newline="") as f:

    w = csv.writer(f)

    w.writerow([
        "dataset","scenario","threshold_g_kg",
        "subgroup","n_records",
        "risk_64_pct","risk_128_pct",
        "difference_pp","fp_128_pct","fn_128_pct"
    ])

    for name,values in datasets:

        x,counts = np.unique(
            values,return_counts=True
        )

        truth = x>=T

        for label,cv in [
            ("low_cv_3.8pct",0.038),
            ("low_cv_5pct",0.05)
        ]:

            p64 = integrate(x,cv,64)
            p128 = integrate(x,cv,128)

            risk64 = np.where(
                truth,1-p64,p64
            )

            risk128 = np.where(
                truth,1-p128,p128
            )

            fp = np.where(truth,0,p128)
            fn = np.where(truth,1-p128,0)

            groups = {
                "all":np.ones(len(x),dtype=bool),
                "near5":np.abs(x-T)<=0.05*T + 1e-12,
                "near10":np.abs(x-T)<=0.10*T + 1e-12
            }

            for group,mask in groups.items():

                weights = counts[mask]

                def average(y):
                    return 100*np.average(
                        y[mask],weights=weights
                    )

                r64 = average(risk64)
                r128 = average(risk128)

                diff = abs(r64-r128)
                diffs.append(diff)

                w.writerow([
                    name,label,T,group,
                    weights.sum(),
                    r64,r128,diff,
                    average(fp),average(fn)
                ])

                print(
                    f"{name} | {label} | "
                    f"{group} | "
                    f"Risk={r128:.6f}% | "
                    f"Diff={diff:.9f} pp"
                )

print("\nREFINED CONVERGENCE")
print("Scenarios checked:",len(diffs))
print("Maximum difference:",max(diffs),"pp")

print(
    "STATUS:",
    "PASS" if max(diffs)<0.001 else "REVIEW"
)

print("\nREFINEMENT COMPLETED")
print("Output:",output)

