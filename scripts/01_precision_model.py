import csv
import math
import random
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
INPUT = BASE / "data/Hjelset/IQC_lot_statistics.csv"
OUT = BASE / "results/tables"

OUT.mkdir(parents=True, exist_ok=True)

SEED = 20261210
N_SIM = 100000
FACTOR = 0.0374

rows = []

with INPUT.open() as f:
    for r in csv.DictReader(f):
        if (
            r["instrument"] == "ALL"
            and r["selection"] == "Accepted"
        ):
            rows.append(r)

if len(rows) != 6:
    raise ValueError(
        f"Expected 6 control lots, found {len(rows)}"
    )

def pooled_stats(control):
    data = [r for r in rows if r["control"] == control]

    if not data:
        raise ValueError(f"No records for {control}")

    n = sum(int(r["n"]) for r in data)

    mean = sum(
        int(r["n"]) * float(r["mean"])
        for r in data
    ) / n

    cv = math.sqrt(
        sum(
            (int(r["n"]) - 1) * float(r["cv_pct"])**2
            for r in data
        ) /
        sum(int(r["n"]) - 1 for r in data)
    )

    return n, mean, cv

n1, c1, cv1 = pooled_stats("AEC-N")
n2, c2, cv2 = pooled_stats("AEC-A")

s1 = c1 * cv1 / 100
s2 = c2 * cv2 / 100

b2 = (s2**2 - s1**2) / (c2**2 - c1**2)
a2 = s1**2 - b2 * c1**2

if a2 < 0 or b2 < 0:
    raise ValueError("Invalid variance model")

a = math.sqrt(a2)
b = math.sqrt(b2)

def sd_model(c):
    return math.sqrt(a2 + b2 * c**2)

def cv_model(c):
    return 100 * sd_model(c) / c

print("ETHANOL-MC V0.1")
print("=" * 60)

print("\nPOOLED IQC RESULTS")

print(
    f"AEC-N: N={n1}, Mean={c1:.4f}, "
    f"CV={cv1:.4f}%"
)

print(
    f"AEC-A: N={n2}, Mean={c2:.4f}, "
    f"CV={cv2:.4f}%"
)

print("\nVARIANCE MODEL")
print(f"a = {a:.6f} mmol/L")
print(f"b = {b:.6f}")

thresholds = [20/105.5, 50/105.5, 100/105.5, 120/105.5]

print("\nPRECISION AT DECISION THRESHOLDS")

with (OUT / "precision_at_thresholds.csv").open(
    "w", newline=""
) as f:

    w = csv.writer(f)

    w.writerow([
        "threshold_g_kg",
        "serum_mmol_L",
        "sd_mmol_L",
        "cv_pct",
        "below_low_iqc"
    ])

    for t in thresholds:
        c = t / FACTOR
        sd = sd_model(c)
        cv = cv_model(c)

        print(
            f"{t:.2f} promille | "
            f"Serum={c:.4f} mmol/L | "
            f"SD={sd:.4f} | CV={cv:.3f}%"
        )

        w.writerow([
            t, c, sd, cv, c < c1
        ])

with (OUT / "precision_curve.csv").open(
    "w", newline=""
) as f:

    w = csv.writer(f)

    w.writerow([
        "concentration_mmol_L",
        "sd_mmol_L",
        "cv_pct"
    ])

    for i in range(22, 1081):
        c = i / 10
        w.writerow([
            c, sd_model(c), cv_model(c)
        ])

print("\nMONTE CARLO SIMULATION")

models = {
    "P1_constant_local_low": lambda c: c * cv1 / 100,
    "P2_concentration_dependent": sd_model,
    "P3_constant_5pct": lambda c: c * 0.05
}

offsets = [-20, -10, -5, -2, -1, 0,
           1, 2, 5, 10, 20]

output = OUT / "precision_misclassification.csv"

rng = random.Random(SEED)

# Common random numbers across scenarios
z = [rng.gauss(0, 1) for _ in range(N_SIM)]

with output.open("w", newline="") as f:

    w = csv.writer(f)

    w.writerow([
        "model",
        "threshold_g_kg",
        "relative_offset_pct",
        "true_g_kg",
        "true_serum_mmol_L",
        "n_sim",
        "above_threshold_pct",
        "false_positive_pct",
        "false_negative_pct",
        "discordance_pct",
        "mc_se_percentage_points"
    ])

    for model, sd_function in models.items():

        for t in thresholds:

            for offset in offsets:

                true_bac = t * (1 + offset / 100)
                c = true_bac / FACTOR
                sd = sd_function(c)

                true_positive = offset >= 0

                above = 0

                for error in z:

                    measured = max(0, c + sd * error)

                    # Local reporting resolution
                    reported = round(measured, 1)

                    # Below reporting limit
                    positive = (
                        reported >= 2.2
                        and reported * FACTOR >= t
                    )

                    above += int(positive)

                p = above / N_SIM

                fp = p if not true_positive else None
                fn = 1 - p if true_positive else None

                discordance = (
                    1 - p if true_positive else p
                )

                mc_se = math.sqrt(
                    discordance * (1 - discordance)
                    / N_SIM
                ) * 100

                w.writerow([
                    model,
                    t,
                    offset,
                    true_bac,
                    c,
                    N_SIM,
                    100 * p,
                    None if fp is None else 100 * fp,
                    None if fn is None else 100 * fn,
                    100 * discordance,
                    mc_se
                ])

            print(f"Completed: {model} | {t} promille")

print("\nSIMULATION COMPLETED")

print("\nOUTPUT FILES:")
print(OUT / "precision_at_thresholds.csv")
print(OUT / "precision_curve.csv")
print(output)

