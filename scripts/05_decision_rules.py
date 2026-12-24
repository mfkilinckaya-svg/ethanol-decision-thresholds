import csv
import math
from pathlib import Path
import numpy as np

BASE = Path(__file__).resolve().parents[1]
OUT = BASE / "results/tables"

SEED = 20261212
N_REP = 200

FACTOR = 0.0374
MOLAR = 0.04608
DENSITY = 1.055
R_MEAN = 1.14
R_SD = 0.041
U_CAL = 0.0227

THRESHOLDS = [20/105.5, 50/105.5, 100/105.5, 120/105.5]
FRACTIONS = [0.25, 0.50, 1.00]

BIAS_MODELS = [
    ("E3_no_bias", 0.0),
    ("E4_EQA_mean", -0.027625)
]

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

    return np.array(values)

mimic = load_numeric(
    "data/MIMIC_IV/ethanol_numeric_only.csv"
)

fars = load_numeric(
    "data/FARS/fars_ethanol_clean.csv"
)

datasets = [
    ("MIMIC_numeric", mimic/4.608*FACTOR),
    ("FARS_all_numeric", fars/(100*DENSITY)),
    ("FARS_positive", fars[fars>0]/(100*DENSITY))
]

strategies = [
    "S0_single",
    "S1_duplicate_all",
    "S2_selective_duplicate",
    "S3_gray5",
    "S4_gray10",
    "S5_uncertainty_guard",
    "S6_selective_guard"
]

def report_bac(x):
    rounded = np.round(np.maximum(x,0),1)
    return np.where(
        rounded < 2.2, 0.0, rounded*FACTOR
    )

def classify(y,t,width=0):

    if width == 0:
        return np.where(y>=t,1,0)

    return np.where(
        y<t-width,0,
        np.where(y>=t+width,1,-1)
    )

def pct(a,b):
    return 100*a/b if b else float("nan")

output = OUT/"decision_strategy_results.csv"

print("ETHANOL-MC V0.5")
print("="*65)
print("Replicates:", N_REP)
print("Calibration uncertainty:", U_CAL)

with output.open("w",newline="") as f:

    w = csv.writer(f)

    w.writerow([
        "dataset","bias_model",
        "independent_variance_fraction",
        "threshold_g_kg","subgroup",
        "strategy","n_records","n_replicates",
        "false_positive_pct",
        "false_negative_pct",
        "misclassification_pct",
        "indeterminate_pct",
        "correct_definitive_pct",
        "error_among_definitive_pct",
        "additional_measurements_pct"
    ])

    for di,(name,true_bac) in enumerate(datasets):

        n = len(true_bac)

        for bias_name,bias in BIAS_MODELS:

            for fraction in FRACTIONS:

                print(
                    "\nRunning:", name,
                    bias_name,
                    "Independent fraction:", fraction,
                    flush=True
                )

                rng = np.random.default_rng(SEED+di)

                stats = {
                    (t,g,s): np.zeros(5)
                    for t in THRESHOLDS
                    for g in ["all","near10"]
                    for s in strategies
                }

                groups = {}

                for t in THRESHOLDS:

                    groups[t] = {
                        "all": np.ones(n,dtype=bool),
                        "near10":
                            np.abs(true_bac-t)<=0.10*t + 1e-12
                    }

                for rep in range(N_REP):

                    ratio = rng.normal(R_MEAN,R_SD,n)

                    serum = (
                        true_bac*DENSITY*ratio/MOLAR
                    )

                    cal = 1+U_CAL*rng.standard_normal()

                    sigma = np.sqrt(a2+b2*serum**2)

                    shared = (
                        sigma*math.sqrt(1-fraction)
                        *rng.standard_normal(n)
                    )

                    independent_sd = (
                        sigma*math.sqrt(fraction)
                    )

                    mu = serum*(1+bias)*cal

                    y1 = (
                        mu+shared
                        +independent_sd
                        *rng.standard_normal(n)
                    )

                    y2 = (
                        mu+shared
                        +independent_sd
                        *rng.standard_normal(n)
                    )

                    bac1 = report_bac(y1)
                    bac2 = report_bac((y1+y2)/2)

                    for t in THRESHOLDS:

                        truth = true_bac>=t

                        retest = (
                            np.abs(bac1-t)<=0.10*t + 1e-12
                        )

                        selective = np.where(
                            retest,bac2,bac1
                        )

                        c_threshold = t/FACTOR

                        cv = (
                            math.sqrt(
                                a2+b2*c_threshold**2
                            )/c_threshold
                        )

                        u_single = math.sqrt(
                            cv**2
                            +U_CAL**2
                            +(R_SD/R_MEAN)**2
                        )

                        u_duplicate = math.sqrt(
                            cv**2*(1-fraction/2)
                            +U_CAL**2
                            +(R_SD/R_MEAN)**2
                        )

                        guard_single = 2*t*u_single

                        guard_selective = 2*t*np.where(
                            retest,u_duplicate,u_single
                        )

                        d_selective = np.where(
                            selective<t-guard_selective,
                            0,
                            np.where(
                                selective>=t+guard_selective,
                                1,-1
                            )
                        )

                        results = {
                            "S0_single":
                                (classify(bac1,t),0),
                            "S1_duplicate_all":
                                (classify(bac2,t),1),
                            "S2_selective_duplicate":
                                (classify(selective,t),retest),
                            "S3_gray5":
                                (classify(bac1,t,0.05*t),0),
                            "S4_gray10":
                                (classify(bac1,t,0.10*t),0),
                            "S5_uncertainty_guard":
                                (classify(
                                    bac1,t,guard_single
                                ),0),
                            "S6_selective_guard":
                                (d_selective,retest)
                        }

                        for g,mask in groups[t].items():

                            total = mask.sum()

                            for strategy,(decision,extra) in (
                                results.items()
                            ):

                                fp = (
                                    mask & ~truth
                                    & (decision==1)
                                ).sum()

                                fn = (
                                    mask & truth
                                    & (decision==0)
                                ).sum()

                                ind = (
                                    mask & (decision==-1)
                                ).sum()

                                extra_n = (
                                    total*extra
                                    if np.isscalar(extra)
                                    else (mask & extra).sum()
                                )

                                stats[(t,g,strategy)] += [
                                    total,fp,fn,ind,extra_n
                                ]

                for (t,g,strategy),s in stats.items():

                    total,fp,fn,ind,extra = s

                    definite = total-ind
                    correct = total-fp-fn-ind
                    risk = pct(fp+fn,total)

                    w.writerow([
                        name,bias_name,fraction,
                        t,g,strategy,
                        int(total/N_REP),N_REP,
                        pct(fp,total),
                        pct(fn,total),
                        risk,
                        pct(ind,total),
                        pct(correct,total),
                        pct(fp+fn,definite),
                        pct(extra,total)
                    ])

                    if (
                        g=="all"
                        and fraction==0.5
                        and t in [20/105.5,120/105.5]
                    ):
                        print(
                            f"{strategy:25s} | "
                            f"T={t:.2f} | "
                            f"Risk={risk:.4f}% | "
                            f"Gray={pct(ind,total):.3f}% | "
                            f"Extra={pct(extra,total):.3f}%",
                            flush=True
                        )

print("\nDECISION RULE SIMULATION COMPLETED")
print("Output:",output)

