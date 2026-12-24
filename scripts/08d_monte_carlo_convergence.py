import csv
import math
from pathlib import Path
import numpy as np

BASE = Path(__file__).resolve().parents[1]
OUT = BASE / "results/tables"

SEED = 20261214
N_REP = 1000
CHECKPOINTS = [200, 500, 1000]

FACTOR = 0.0374
MOLAR = 0.04608
DENSITY = 1.055
R_MEAN = 1.14
R_SD = 0.041
U_CAL = 0.0227
BIAS = -0.027625

THRESHOLDS = [20/105.5, 50/105.5, 100/105.5, 120/105.5]

with (OUT/"precision_at_thresholds.csv").open() as f:
    pr = list(csv.DictReader(f))

c1 = float(pr[0]["serum_mmol_L"])
c2 = float(pr[-1]["serum_mmol_L"])
s1 = float(pr[0]["sd_mmol_L"])
s2 = float(pr[-1]["sd_mmol_L"])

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
    ("FARS_all_numeric", fars/105.5)
]

reference = {}

with (OUT/"sensitivity_analysis.csv").open() as f:

    for r in csv.DictReader(f):

        if (
            r["scenario"]=="baseline"
            and int(r["quadrature_order"])==80
        ):
            key = (
                r["dataset"],
                float(r["threshold_g_kg"]),
                r["subgroup"]
            )

            reference[key] = float(
                r["discordance_pct"]
            )

output = OUT/"monte_carlo_convergence.csv"

print("ETHANOL-MC V0.8d")
print("="*65)

with output.open("w",newline="") as f:

    w = csv.writer(f)

    w.writerow([
        "dataset","threshold_g_kg",
        "subgroup","n_records",
        "n_replicates",
        "mean_risk_pct",
        "mc_se_percentage_points",
        "quadrature_risk_pct",
        "absolute_difference_pp",
        "standardized_difference",
        "risk_p025_pct","risk_p975_pct"
    ])

    for di,(name,truth_bac) in enumerate(datasets):

        n = len(truth_bac)
        rng = np.random.default_rng(SEED+di)

        print("\nDATASET:",name,"N =",n,flush=True)

        groups = {}
        results = {}

        population_masks = {
            name:np.ones(n,dtype=bool)
        }

        if name=="FARS_all_numeric":
            population_masks["FARS_positive"] = (
                truth_bac>0
            )

        for pop,pmask in population_masks.items():

            for t in THRESHOLDS:

                distance = np.abs(truth_bac-t)/t

                for g,mask in [
                    ("all",pmask),
                    ("near5",pmask & (distance<=0.05 + 1e-9)),
                    ("near10",pmask & (distance<=0.10 + 1e-9))
                ]:
                    key = (pop,t,g)
                    groups[key] = mask
                    results[key] = np.zeros(N_REP)

        for rep in range(N_REP):

            ratio = rng.normal(R_MEAN,R_SD,n)

            serum = (
                truth_bac*DENSITY*ratio/MOLAR
            )

            cal = 1+U_CAL*rng.standard_normal()

            sd = np.sqrt(a2+b2*serum**2)

            measured = (
                serum*(1+BIAS)*cal
                +sd*rng.standard_normal(n)
            )

            for t in THRESHOLDS:

                cutoff = (
                    math.ceil(t/FACTOR*10-1e-10)/10
                    -0.05
                )

                error = (
                    (measured>=cutoff)
                    !=(truth_bac>=t)
                )

                for pop in population_masks:

                    for g in ["all","near5","near10"]:

                        key = (pop,t,g)
                        mask = groups[key]

                        results[key][rep] = (
                            100*error[mask].mean()
                        )

            if rep+1 in CHECKPOINTS:
                print(
                    "Completed replicates:",
                    rep+1,
                    flush=True
                )

        for key,risks in results.items():

            pop,t,g = key
            ref = reference[key]

            for nr in CHECKPOINTS:

                x = risks[:nr]

                mean = float(x.mean())
                se = float(
                    x.std(ddof=1)/math.sqrt(nr)
                )

                diff = abs(mean-ref)

                z = (
                    diff/se if se>0
                    else float("nan")
                )

                lo,hi = np.quantile(
                    x,[0.025,0.975]
                )

                w.writerow([
                    pop,t,g,
                    int(groups[key].sum()),
                    nr,mean,se,ref,diff,z,lo,hi
                ])

                if g=="all" and t in [20/105.5,120/105.5]:

                    print(
                        f"{pop:20s} | "
                        f"T={t:.2f} | "
                        f"Rep={nr:4d} | "
                        f"Risk={mean:.6f}% | "
                        f"Ref={ref:.6f}% | "
                        f"MCSE={se:.6f} pp"
                    )

print("\nMONTE CARLO CONVERGENCE COMPLETED")
print("Output:",output)

