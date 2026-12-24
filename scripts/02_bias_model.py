import csv
import math
import random
from bisect import bisect_left
from decimal import Decimal, ROUND_CEILING
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
OUT = BASE / "results/tables"

SEED = 20261210
N_SIM = 1000000
FACTOR = 0.0374

with (OUT / "precision_at_thresholds.csv").open() as f:
    rows = list(csv.DictReader(f))

c1 = float(rows[0]["serum_mmol_L"])
c2 = float(rows[-1]["serum_mmol_L"])
s1 = float(rows[0]["sd_mmol_L"])
s2 = float(rows[-1]["sd_mmol_L"])

b2 = (s2**2 - s1**2) / (c2**2 - c1**2)
a2 = s1**2 - b2 * c1**2

assert a2 >= 0 and b2 >= 0

def sd(c):
    return math.sqrt(a2 + b2 * c**2)

def cutoff(t):
    # Minimum unrounded concentration resulting
    # in a positive classification after rounding
    q = Decimal(str(t)) / Decimal("0.0374")
    step = Decimal("0.1")
    q = max(q, Decimal("2.2"))
    rounded = (
        (q / step).to_integral_value(
            rounding=ROUND_CEILING
        ) * step
    )
    return float(rounded - step / 2)

def normal_cdf(x):
    return 0.5 * math.erfc(-x / math.sqrt(2))

print("ETHANOL-MC V0.2")
print("=" * 55)

print("\nPRECISION MODEL")
print(f"a = {math.sqrt(a2):.6f} mmol/L")
print(f"b = {math.sqrt(b2):.6f}")

# Validate previous Monte Carlo results
max_diff = 0
n_checked = 0
flags = 0

with (OUT / "precision_misclassification.csv").open() as f:
    for r in csv.DictReader(f):

        if r["model"] != "P2_concentration_dependent":
            continue

        t = float(r["threshold_g_kg"])
        c = float(r["true_serum_mmol_L"])
        offset = float(r["relative_offset_pct"])
        n = int(r["n_sim"])

        p = normal_cdf((c - cutoff(t)) / sd(c))
        risk = p if offset < 0 else 1 - p

        observed = float(r["discordance_pct"])
        expected = 100 * risk
        diff = abs(observed - expected)

        se = 100 * math.sqrt(risk * (1-risk) / n)

        if diff > 4 * se + 100/n:
            flags += 1

        max_diff = max(max_diff, diff)
        n_checked += 1

print("\nVALIDATION OF MODULE 01")
print("Scenarios checked:", n_checked)
print(f"Maximum difference: {max_diff:.4f} percentage points")
print("Scenarios flagged:", flags)

# Common random numbers
rng = random.Random(SEED)
z = sorted(rng.gauss(0, 1) for _ in range(N_SIM))

scenarios = {
    "B0_no_bias": 0.0,
    "B1_EQA_2026_mean": -2.7625,
    "B2_EQA_max_negative": -4.43,
    "B3_positive_stress": 5.0
}

thresholds = [20/105.5, 50/105.5, 100/105.5, 120/105.5]
offsets = [-20, -10, -5, -2, -1, 0,
           1, 2, 5, 10, 20]

output = OUT / "bias_misclassification.csv"

print("\nBIAS SIMULATION")

with output.open("w", newline="") as f:

    w = csv.writer(f)

    w.writerow([
        "scenario",
        "bias_pct",
        "threshold_g_kg",
        "relative_offset_pct",
        "true_g_kg",
        "n_sim",
        "false_positive_pct",
        "false_negative_pct",
        "discordance_pct",
        "analytical_risk_pct",
        "mc_se_percentage_points"
    ])

    for scenario, bias in scenarios.items():

        for t in thresholds:

            for offset in offsets:

                true_bac = t * (1 + offset/100)
                c = true_bac / FACTOR

                mu = c * (1 + bias/100)
                sigma = sd(c)

                z_cutoff = (cutoff(t) - mu) / sigma

                above = N_SIM - bisect_left(z, z_cutoff)
                p = above / N_SIM

                fp = p if offset < 0 else None
                fn = 1-p if offset >= 0 else None

                risk = p if offset < 0 else 1-p

                p_exact = normal_cdf(-z_cutoff)
                risk_exact = (
                    p_exact if offset < 0
                    else 1-p_exact
                )

                se = math.sqrt(
                    risk * (1-risk) / N_SIM
                ) * 100

                w.writerow([
                    scenario,
                    bias,
                    t,
                    offset,
                    true_bac,
                    N_SIM,
                    None if fp is None else 100*fp,
                    None if fn is None else 100*fn,
                    100*risk,
                    100*risk_exact,
                    se
                ])

                if offset in [-5, 5]:
                    print(
                        f"{scenario:24s} | "
                        f"T={t:.2f} | "
                        f"Offset={offset:+3d}% | "
                        f"Risk={100*risk:.3f}%"
                    )

print("\nBIAS SIMULATION COMPLETED")
print("Output:", output)

