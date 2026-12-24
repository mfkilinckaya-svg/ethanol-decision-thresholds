import csv
import math
from pathlib import Path
import numpy as np

BASE = Path(__file__).resolve().parents[1]
OUT = BASE / "results/tables"

SEED = 20261210
N_REP = 1000
CHECKPOINTS = [200, 500, 1000]

FACTOR = 0.0374
MOLAR = 0.04608
DENSITY = 1.055

R_MATCHED = MOLAR / (DENSITY * FACTOR)
R_SD = 0.041
U_CAL = 0.0227

INDEPENDENT_FRACTION = 0.5

THRESHOLDS = [20/105.5, 50/105.5, 100/105.5, 120/105.5]

MODELS = [
    ("B_offset_neutral", R_MATCHED, 0.0),
    ("D_combined_offsets", 1.14, -0.027625)
]

STRATEGIES = [
    "S0_single",
    "S1_duplicate",
    "S2_selective_duplicate",
    "S3_grey_5pct",
    "S4_grey_10pct",
    "S5_guard_band",
    "S6_selective_guard"
]

METRICS = [
    "fp_pct",
    "fn_pct",
    "error_pct",
    "indeterminate_pct",
    "correct_pct",
    "extra_measurements_pct"
]

with (OUT/"precision_at_thresholds.csv").open() as f:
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

    with (BASE/path).open() as f:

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
    ("FARS_all_numeric", fars/105.5)
]

def report(raw):

    rounded = np.round(raw, 1)

    return np.where(
        rounded < 2.2,
        0.0,
        rounded * FACTOR
    )

def classify(y, t, margin=0):

    if np.isscalar(margin) and margin == 0:
        return (y >= t).astype(np.int8)

    return np.where(
        y < t-margin,
        0,
        np.where(y >= t+margin, 1, -1)
    ).astype(np.int8)

def strategy_results(
    raw1, raw2, t, ratio_mean
):

    y1 = report(raw1)
    ymean = report((raw1+raw2)/2)

    selected = np.abs(y1-t) <= 0.10*t + 1e-12

    selective = np.where(
        selected, ymean, y1
    )

    c = t/FACTOR

    cv = math.sqrt(a2+b2*c*c)/c

    conversion_cv = R_SD/ratio_mean

    # Symmetric expanded uncertainty guard band.
    # Systematic offsets are not corrected here.

    guard = 2*t*math.sqrt(
        cv**2+U_CAL**2+conversion_cv**2
    )

    effective_cv = cv*np.sqrt(
        np.where(
            selected,
            1-INDEPENDENT_FRACTION/2,
            1.0
        )
    )

    selective_guard = 2*t*np.sqrt(
        effective_cv**2
        +U_CAL**2+conversion_cv**2
    )

    return [
        (classify(y1,t), False),
        (classify(ymean,t), True),
        (classify(selective,t), selected),
        (classify(y1,t,0.05*t), False),
        (classify(y1,t,0.10*t), False),
        (classify(y1,t,guard), False),
        (
            classify(selective,t,selective_guard),
            selected
        )
    ]

def metrics(decision, truth, extra, mask):

    d = decision[mask]
    tr = truth[mask]

    fp = np.mean((d == 1) & (~tr))
    fn = np.mean((d == 0) & tr)
    grey = np.mean(d == -1)
    correct = np.mean(
        (d != -1) & (d == tr)
    )

    extra_rate = (
        float(extra)
        if np.isscalar(extra)
        else np.mean(extra[mask])
    )

    return 100*np.array([
        fp, fn, fp+fn,
        grey, correct, extra_rate
    ])

results = {}
sizes = {}

print("ETHANOL-MC V0.9c", flush=True)
print("="*70, flush=True)

for di,(name,x) in enumerate(DATASETS):

    n = len(x)
    rng = np.random.default_rng(SEED+di)

    print(
        "\nDATASET:",name,"N =",n,
        flush=True
    )

    populations = {
        name:np.ones(n,dtype=bool)
    }

    if name == "FARS_all_numeric":
        populations["FARS_positive"] = x > 0

    groups = {}

    for pop,pmask in populations.items():

        for t in THRESHOLDS:

            for subgroup,mask in [
                ("all",pmask),
                (
                    "near5",
                    pmask & (np.abs(x-t)<=0.05*t + 1e-12)
                ),
                (
                    "near10",
                    pmask & (np.abs(x-t)<=0.10*t + 1e-12)
                )
            ]:

                gkey = (pop,t,subgroup)
                groups[gkey] = mask

                for model,_,_ in MODELS:

                    for strategy in STRATEGIES:

                        key = (
                            pop,model,t,
                            subgroup,strategy
                        )

                        results[key] = np.empty(
                            (N_REP,len(METRICS))
                        )

                        sizes[key] = int(mask.sum())

    for rep in range(N_REP):

        # Common random numbers for B and D.
        # Shared ratio and calibration for duplicates.

        z_ratio = rng.standard_normal(n)
        z_cal = rng.standard_normal()

        z_shared = rng.standard_normal(n)
        z1 = rng.standard_normal(n)
        z2 = rng.standard_normal(n)

        f = INDEPENDENT_FRACTION

        err1 = (
            math.sqrt(1-f)*z_shared
            +math.sqrt(f)*z1
        )

        err2 = (
            math.sqrt(1-f)*z_shared
            +math.sqrt(f)*z2
        )

        for model,rm,bias in MODELS:

            ratio = rm + R_SD*z_ratio

            serum = (
                x*DENSITY*ratio/MOLAR
            )

            mu = (
                serum*(1+bias)
                *(1+U_CAL*z_cal)
            )

            sd = np.sqrt(a2+b2*serum**2)

            raw1 = mu+sd*err1
            raw2 = mu+sd*err2

            for t in THRESHOLDS:

                truth = x >= t

                outcomes = strategy_results(
                    raw1,raw2,t,rm
                )

                for strategy,(decision,extra) in zip(
                    STRATEGIES,outcomes
                ):

                    for pop in populations:

                        for subgroup in [
                            "all","near5","near10"
                        ]:

                            gkey = (pop,t,subgroup)

                            key = (
                                pop,model,t,
                                subgroup,strategy
                            )

                            results[key][rep] = metrics(
                                decision,truth,extra,
                                groups[gkey]
                            )

        if rep+1 in CHECKPOINTS:

            print(
                "Completed replicates:",rep+1,
                flush=True
            )

output = OUT/"offset_neutral_strategies.csv"

with output.open("w",newline="") as f:

    w = csv.writer(f)

    w.writerow([
        "dataset","model","threshold_g_kg",
        "subgroup","strategy","n_records",
        "n_replicates",
        *METRICS,
        "error_mcse_pp",
        "error_p025_pct",
        "error_p975_pct",
        "error_reduction_vs_single_pp",
        "paired_reduction_mcse_pp"
    ])

    for key,data in results.items():

        pop,model,t,group,strategy = key

        single = results[
            (pop,model,t,group,"S0_single")
        ]

        for nr in CHECKPOINTS:

            d = data[:nr]
            avg = d.mean(axis=0)

            err = d[:,2]

            se = err.std(ddof=1)/math.sqrt(nr)

            lo,hi = np.quantile(
                err,[0.025,0.975]
            )

            reduction = (
                single[:nr,2]-err
            )

            reduction_se = (
                reduction.std(ddof=1)
                /math.sqrt(nr)
            )

            assert abs(
                avg[0]+avg[1]-avg[2]
            ) < 1e-8

            assert abs(
                avg[2]+avg[3]+avg[4]-100
            ) < 1e-8

            w.writerow([
                *key,sizes[key],nr,
                *avg,se,lo,hi,
                reduction.mean(),
                reduction_se
            ])

print("\nPRIMARY DECISION STRATEGY RESULTS")
print("="*70)

for pop in [
    "MIMIC_numeric",
    "FARS_all_numeric",
    "FARS_positive"
]:

    for t in [20/105.5,120/105.5]:

        for model,_,_ in MODELS:

            print(
                f"\n{pop} | T={t:.2f} | {model}"
            )

            for strategy in STRATEGIES:

                key = (
                    pop,model,t,"all",strategy
                )

                avg = results[key].mean(axis=0)

                print(
                    f"{strategy:25s} | "
                    f"FP={avg[0]:7.4f}% | "
                    f"FN={avg[1]:7.4f}% | "
                    f"Error={avg[2]:7.4f}% | "
                    f"Grey={avg[3]:7.4f}% | "
                    f"Extra={avg[5]:7.4f}%"
                )

# Independent quadrature reference
# for the single-measurement strategy.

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
        ] = float(r["discordance_pct"])

z_values = []

for key,data in results.items():

    pop,model,t,group,strategy = key

    if strategy != "S0_single":
        continue

    ref = reference[(pop,model,t,group)]

    err = data[:,2]

    se = err.std(ddof=1)/math.sqrt(N_REP)

    diff = abs(err.mean()-ref)

    z = (
        diff/se if se>0
        else (0.0 if diff==0 else np.inf)
    )

    z_values.append(z)

print("\nNUMERICAL VALIDATION")
print("="*70)

print("Single-measurement comparisons:",len(z_values))
print("Maximum MCSE ratio:",max(z_values))

print(
    "Differences > 3 MCSE:",
    sum(z>3 for z in z_values)
)

print(
    "Differences > 5 MCSE:",
    sum(z>5 for z in z_values)
)

print(
    "Strategy combinations:",
    len(results)
)

print(
    "STATUS:",
    "PASS" if max(z_values)<=5 else "REVIEW"
)

print("\nOFFSET-NEUTRAL STRATEGIES COMPLETED")
print("Output:",output)

