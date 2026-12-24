import csv
import math
from pathlib import Path
from collections import Counter
from decimal import Decimal, ROUND_CEILING
import numpy as np

BASE = Path(__file__).resolve().parents[1]
OUT = BASE / "results/tables"

SEED = 20261210
N_REP = 200

FACTOR = 0.0374
MOLAR = 0.04608
DENSITY = 1.055
R_MEAN = 1.14
R_SD = 0.041
U_CAL = 0.0227

MATCHED_RATIO = MOLAR / (DENSITY * FACTOR)

THRESHOLDS = [20/105.5, 50/105.5, 100/105.5, 120/105.5]

SCENARIOS = [
    ("E0_precision", False, False, 0.0),
    ("E1_precision_cal", False, True, 0.0),
    ("E2_precision_matrix", True, False, 0.0),
    ("E3_precision_cal_matrix", True, True, 0.0),
    ("E4_EQA_mean", True, True, -0.027625),
    ("E5_EQA_max_negative", True, True, -0.0443),
    ("E6_positive_stress", True, True, 0.05)
]

with (OUT / "precision_at_thresholds.csv").open() as f:
    pr = list(csv.DictReader(f))

c1 = float(pr[0]["serum_mmol_L"])
c2 = float(pr[-1]["serum_mmol_L"])
s1 = float(pr[0]["sd_mmol_L"])
s2 = float(pr[-1]["sd_mmol_L"])

b2 = (s2*s2-s1*s1)/(c2*c2-c1*c1)
a2 = s1*s1-b2*c1*c1

assert a2 >= 0 and b2 >= 0

def load(name):
    with (BASE/name).open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))

def numeric(rows):
    values = []
    for r in rows:
        if r["result_type"] != "numeric":
            continue
        try:
            x = float(r["ethanol_mg_dL"])
        except (ValueError, TypeError):
            continue
        if math.isfinite(x) and x >= 0:
            values.append(x)
    return np.array(values, dtype=float)

def cutoff(t):
    q = Decimal(str(t))/Decimal("0.0374")
    step = Decimal("0.1")
    q = max(q, Decimal("2.2"))
    return float(
        (q/step).to_integral_value(
            rounding=ROUND_CEILING
        )*step-step/2
    )

mimic = load("data/MIMIC_IV/ethanol_clean.csv")
first = load("data/MIMIC_IV/ethanol_first_per_patient.csv")
fars = load("data/FARS/fars_ethanol_clean.csv")

first_all = {}

for r in mimic:
    key = r["subject_id"]

    if key not in first_all:
        first_all[key] = r
    elif (
        r["charttime"], r["labevent_id"]
    ) < (
        first_all[key]["charttime"],
        first_all[key]["labevent_id"]
    ):
        first_all[key] = r

first_all = list(first_all.values())

datasets = [
    ("MIMIC_numeric", "serum", numeric(mimic)),
    ("MIMIC_first_selected_numeric", "serum", numeric(first)),
    ("MIMIC_first_all_numeric", "serum", numeric(first_all)),
    ("FARS_all_numeric", "blood", numeric(fars)),
    ("FARS_positive", "blood", numeric(fars)[numeric(fars)>0]),
    ("FARS_fatal_numeric", "blood",
     numeric([r for r in fars if r["inj_sev"]=="4"])),
    ("FARS_nonfatal_known", "blood",
     numeric([r for r in fars if r["inj_sev"] in
              {"0","1","2","3","5"}]))
]

print("ETHANOL-MC V0.4")
print("="*65)
print("Replicates:", N_REP)
print("Calibration standard uncertainty:", U_CAL)
print("MIMIC first-all categories:",
      dict(Counter(r["result_type"] for r in first_all)))

output = OUT / "empirical_misclassification.csv"

header = [
    "dataset", "scenario", "threshold_g_kg",
    "subgroup", "n_records", "n_replicates",
    "mean_eligible_per_replicate",
    "mean_below_per_replicate",
    "mean_above_per_replicate",
    "false_positive_pct_all",
    "false_negative_pct_all",
    "discordance_pct",
    "false_positive_pct_below",
    "false_negative_pct_above",
    "risk_p025_pct",
    "risk_p975_pct"
]

with output.open("w", newline="") as f:

    w = csv.writer(f)
    w.writerow(header)

    for di,(name,matrix,values) in enumerate(datasets):

        n = len(values)

        print("\nDATASET:", name, "N =", n, flush=True)

        for scenario,use_matrix,use_cal,bias in SCENARIOS:

            rng = np.random.default_rng(SEED+di)

            stats = {
                (t,g): np.zeros((N_REP,5))
                for t in THRESHOLDS
                for g in ["all","near5","near10","near20"]
            }

            for rep in range(N_REP):

                rz = rng.standard_normal(n)
                ez = rng.standard_normal(n)
                kz = rng.standard_normal()

                ratio = (
                    R_MEAN + R_SD*rz
                    if use_matrix else MATCHED_RATIO
                )

                cal = 1 + U_CAL*kz if use_cal else 1.0

                if matrix == "serum":
                    serum = values/4.608
                    true_bac = serum*MOLAR/(DENSITY*ratio)
                else:
                    true_bac = values/(100*DENSITY)
                    serum = true_bac*DENSITY*ratio/MOLAR

                sd = np.sqrt(a2+b2*serum**2)

                measured = (
                    serum*(1+bias)*cal
                    + sd*ez
                )

                for t in THRESHOLDS:

                    true_above = true_bac >= t
                    obs_above = measured >= cutoff(t)

                    fp = (~true_above) & obs_above
                    fn = true_above & (~obs_above)

                    distance = np.abs(true_bac-t)/t

                    groups = {
                        "all": np.ones(n,dtype=bool),
                        "near5": distance <= 0.05 + 1e-9,
                        "near10": distance <= 0.10 + 1e-9,
                        "near20": distance <= 0.20 + 1e-9
                    }

                    for g,mask in groups.items():

                        stats[(t,g)][rep] = [
                            mask.sum(),
                            (mask & ~true_above).sum(),
                            (mask & true_above).sum(),
                            (mask & fp).sum(),
                            (mask & fn).sum()
                        ]

            for (t,g),s in stats.items():

                total,below,above,fp,fn = s.sum(axis=0)

                def pct(a,b):
                    return 100*a/b if b else float("nan")

                valid = s[:,0]>0
                risks = (
                    100*(s[valid,3]+s[valid,4])
                    /s[valid,0]
                )

                lo,hi = (
                    np.quantile(risks,[0.025,0.975])
                    if len(risks) else [float("nan")]*2
                )

                risk = pct(fp+fn,total)

                w.writerow([
                    name,scenario,t,g,n,N_REP,
                    total/N_REP,
                    below/N_REP,
                    above/N_REP,
                    pct(fp,total),
                    pct(fn,total),
                    risk,
                    pct(fp,below),
                    pct(fn,above),
                    lo,hi
                ])

                if g == "all":
                    print(
                        f"{scenario:26s} | "
                        f"T={t:.2f} | "
                        f"Risk={risk:.4f}%",
                        flush=True
                    )

print("\nEMPIRICAL SIMULATION COMPLETED")
print("Output:",output)

