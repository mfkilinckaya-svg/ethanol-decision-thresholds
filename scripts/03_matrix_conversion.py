import csv
import math
import random
from pathlib import Path
from decimal import Decimal, ROUND_CEILING

BASE = Path(__file__).resolve().parents[1]
OUT = BASE / "results/tables"

SEED = 20261211
N_SIM = 200000

FACTOR = 0.0374
MOLAR_FACTOR = 0.04608

BLOOD_DENSITY = 1.055
RATIO_MEAN = 1.14
RATIO_SD = 0.041

MATCHED_RATIO = MOLAR_FACTOR / (
    BLOOD_DENSITY * FACTOR
)

with (OUT / "precision_at_thresholds.csv").open() as f:
    rows = list(csv.DictReader(f))

c1 = float(rows[0]["serum_mmol_L"])
c2 = float(rows[-1]["serum_mmol_L"])
s1 = float(rows[0]["sd_mmol_L"])
s2 = float(rows[-1]["sd_mmol_L"])

b2 = (s2**2 - s1**2) / (c2**2 - c1**2)
a2 = s1**2 - b2*c1**2

assert a2 >= 0 and b2 >= 0

def sd(c):
    return math.sqrt(a2 + b2*c*c)

def cutoff(t):
    q = Decimal(str(t)) / Decimal("0.0374")
    q = max(q, Decimal("2.2"))
    step = Decimal("0.1")
    rounded = (
        (q/step).to_integral_value(
            rounding=ROUND_CEILING
        ) * step
    )
    return float(rounded-step/2)

rng = random.Random(SEED)

ratios = [
    rng.gauss(RATIO_MEAN, RATIO_SD)
    for _ in range(N_SIM)
]

errors = [
    rng.gauss(0, 1)
    for _ in range(N_SIM)
]

assert min(ratios) > 0

print("ETHANOL-MC V0.3")
print("=" * 60)
print("Blood density:", BLOOD_DENSITY)
print("Ratio mean:", RATIO_MEAN)
print("Ratio SD:", RATIO_SD)
print("HMR-equivalent ratio:", MATCHED_RATIO)

matrix_factor = (
    FACTOR * BLOOD_DENSITY *
    RATIO_MEAN / MOLAR_FACTOR
)

print(
    "Mean conversion deviation:",
    f"{100*(matrix_factor-1):.4f}%"
)

scenarios = [
    ("M0_matched_precision", "matched", True, 0.0),
    ("M1_fixed_ratio_only", "fixed", False, 0.0),
    ("M2_variable_ratio_only", "variable", False, 0.0),
    ("M3_matrix_precision", "variable", True, 0.0),
    ("M4_matrix_mean_bias", "variable", True, -2.7625),
    ("M5_matrix_max_neg_bias", "variable", True, -4.43),
    ("M6_matrix_positive_bias", "variable", True, 5.0)
]

thresholds = [20/105.5, 50/105.5, 100/105.5, 120/105.5]
offsets = [
    -20, -10, -5, -2, -1, 0,
    1, 2, 5, 10, 20
]

output = OUT / "matrix_misclassification.csv"

with output.open("w", newline="") as f:

    w = csv.writer(f)

    w.writerow([
        "scenario",
        "matrix_mode",
        "precision_included",
        "bias_pct",
        "threshold_g_kg",
        "relative_offset_pct",
        "true_g_kg",
        "n_sim",
        "above_threshold_pct",
        "false_positive_pct",
        "false_negative_pct",
        "discordance_pct",
        "mc_se_percentage_points"
    ])

    for scenario, mode, precision, bias in scenarios:

        print("\nRunning:", scenario, flush=True)

        for t in thresholds:

            limit = cutoff(t)

            for offset in offsets:

                true_bac = t*(1+offset/100)

                conversion = (
                    true_bac * BLOOD_DENSITY /
                    MOLAR_FACTOR
                )

                multiplier = 1+bias/100

                if mode in ("matched", "fixed"):

                    ratio = (
                        MATCHED_RATIO
                        if mode == "matched"
                        else RATIO_MEAN
                    )

                    c = conversion*ratio
                    mu = c*multiplier

                    if precision:
                        sigma = sd(c)
                        above = sum(
                            mu+sigma*z >= limit
                            for z in errors
                        )
                    else:
                        above = N_SIM*int(mu >= limit)

                else:

                    above = 0

                    for r,z in zip(ratios, errors):

                        c = conversion*r
                        mu = c*multiplier

                        y = (
                            mu+sd(c)*z
                            if precision else mu
                        )

                        above += int(y >= limit)

                p = above/N_SIM

                fp = p if offset < 0 else None
                fn = 1-p if offset >= 0 else None

                risk = p if offset < 0 else 1-p

                se = 100*math.sqrt(
                    risk*(1-risk)/N_SIM
                )

                w.writerow([
                    scenario, mode, precision, bias,
                    t, offset, true_bac, N_SIM,
                    100*p,
                    None if fp is None else 100*fp,
                    None if fn is None else 100*fn,
                    100*risk, se
                ])

                if offset in [-5, 5]:
                    print(
                        f"T={t:.2f} | "
                        f"Offset={offset:+3d}% | "
                        f"Risk={100*risk:.3f}%",
                        flush=True
                    )

print("\nMATRIX SIMULATION COMPLETED")
print("Output:", output)

