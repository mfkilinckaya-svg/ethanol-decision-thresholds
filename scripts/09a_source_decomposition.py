import csv
import math
from pathlib import Path
import numpy as np
from numpy.polynomial.hermite import hermgauss

BASE = Path(__file__).resolve().parents[1]
OUT = BASE / "results/tables"
OUT.mkdir(parents=True, exist_ok=True)

SEED = 20261210
N_MC = 1_000_000

FACTOR = 0.0374
MOLAR = 0.04608
DENSITY = 1.055

R_MATCHED = MOLAR / (DENSITY * FACTOR)
R_PUBLISHED = 1.14
R_SD = 0.041

U_CAL = 0.0227
EQA_MEAN = -0.027625

THRESHOLDS = [20/105.5, 50/105.5, 100/105.5, 120/105.5]

OFFSETS = [
    -20, -10, -5, -2, -1,
    0,
    1, 2, 5, 10, 20
]

# Reconstruct the original precision function.

with (OUT / "precision_at_thresholds.csv").open() as f:
    pr = list(csv.DictReader(f))

c1 = float(pr[0]["serum_mmol_L"])
c2 = float(pr[-1]["serum_mmol_L"])

s1 = float(pr[0]["sd_mmol_L"])
s2 = float(pr[-1]["sd_mmol_L"])

b2 = (s2*s2 - s1*s1) / (c2*c2 - c1*c1)
a2 = s1*s1 - b2*c1*c1

assert a2 > 0
assert b2 > 0

def analytical_sd(c):
    return np.sqrt(a2 + b2*c*c)

# Scenario definition:
# name, ratio mean, ratio SD,
# EQA deviation, calibrator uncertainty

SCENARIOS = [
    ("P_precision_only",
     R_MATCHED, 0.0, 0.0, 0.0),

    ("A_analytical",
     R_MATCHED, 0.0, 0.0, U_CAL),

    ("B_offset_neutral",
     R_MATCHED, R_SD, 0.0, U_CAL),

    ("C_conversion_offset",
     R_PUBLISHED, R_SD, 0.0, U_CAL),

    ("D_combined_offsets",
     R_PUBLISHED, R_SD, EQA_MEAN, U_CAL),

    ("E_EQA_offset_only",
     R_MATCHED, R_SD, EQA_MEAN, U_CAL),

    ("D_no_calibrator",
     R_PUBLISHED, R_SD, EQA_MEAN, 0.0),

    ("D_EQA_2025_2026",
     R_PUBLISHED, R_SD, -0.01205, U_CAL),

    ("D_EQA_max_negative",
     R_PUBLISHED, R_SD, -0.0443, U_CAL),

    ("D_EQA_positive_5pct",
     R_PUBLISHED, R_SD, 0.05, U_CAL)
]

rng = np.random.default_rng(SEED)

# Common random numbers reduce Monte Carlo
# noise when comparing scenarios.

z_ratio = rng.standard_normal(N_MC)
z_cal = rng.standard_normal(N_MC)
z_imp = rng.standard_normal(N_MC)

def cutoff(t):
    # Equivalent unrounded serum boundary
    # for reporting to one decimal place.
    return (
        math.ceil(t / FACTOR * 10 - 1e-10)
        / 10 - 0.05
    )

def normal_cdf(z):
    z = np.asarray(z)
    return np.fromiter(
        (
            0.5 * math.erfc(-v / math.sqrt(2))
            for v in z.flat
        ),
        dtype=float,
        count=z.size
    ).reshape(z.shape)

def quadrature_positive(x, t, scenario, order=80):

    _, r_mean, r_sd, bias, ucal = scenario

    nodes, weights = hermgauss(order)

    r = (
        r_mean
        + math.sqrt(2) * r_sd * nodes
    )

    weights = weights / math.sqrt(math.pi)

    serum = x * DENSITY * r / MOLAR

    mu = serum * (1 + bias)

    sd = np.sqrt(
        analytical_sd(serum)**2
        + (mu * ucal)**2
    )

    p = normal_cdf(
        (mu - cutoff(t)) / sd
    )

    return float(
        np.clip(p @ weights, 0, 1)
    )

def monte_carlo_positive(x, t, scenario):

    _, r_mean, r_sd, bias, ucal = scenario

    r = r_mean + r_sd * z_ratio

    serum = x * DENSITY * r / MOLAR

    measured = (
        serum * (1 + bias)
        * (1 + ucal * z_cal)
        + analytical_sd(serum) * z_imp
    )

    return float(
        np.mean(measured >= cutoff(t))
    )

def effective_threshold(t, scenario):

    # Find the true concentration giving
    # 50% probability of positive classification.

    lo = t * 0.5
    hi = t * 1.5

    assert quadrature_positive(lo, t, scenario) < 0.5
    assert quadrature_positive(hi, t, scenario) > 0.5

    for _ in range(50):

        mid = (lo + hi) / 2

        if quadrature_positive(
            mid, t, scenario
        ) < 0.5:
            lo = mid
        else:
            hi = mid

    return (lo + hi) / 2

print("ETHANOL-MC V0.9a")
print("=" * 70)

print("Matched serum/blood ratio:", R_MATCHED)

conversion_offset = (
    R_PUBLISHED / R_MATCHED - 1
)

combined_offset = (
    R_PUBLISHED / R_MATCHED
    * (1 + EQA_MEAN) - 1
)

print(
    "Conversion offset (%):",
    100 * conversion_offset
)

print(
    "Combined offset (%):",
    100 * combined_offset
)

print("Precision a^2:", a2)
print("Precision b^2:", b2)

output = OUT / "source_decomposition.csv"
effective_output = OUT / "effective_thresholds.csv"

max_qdiff = 0.0
max_mcz = 0.0
flags = 0
n_checks = 0

summary = {}
effective = {}

with output.open("w", newline="") as f:

    w = csv.writer(f)

    w.writerow([
        "scenario",
        "threshold_g_kg",
        "offset_pct",
        "true_ethanol_g_kg",
        "ratio_mean",
        "ratio_sd",
        "eqa_deviation_pct",
        "calibrator_u_pct",
        "expected_offset_pct",
        "positive_probability_pct",
        "false_positive_pct",
        "false_negative_pct",
        "discordance_pct",
        "mc_discordance_pct",
        "mc_se_pp",
        "mc_quadrature_diff_pp",
        "standardized_difference",
        "quadrature_diff_pp"
    ])

    for scenario in SCENARIOS:

        name, rm, rs, bias, ucal = scenario

        systematic_offset = (
            rm / R_MATCHED
            * (1 + bias) - 1
        )

        print("\nSCENARIO:", name, flush=True)

        for t in THRESHOLDS:

            et = effective_threshold(t, scenario)

            effective[(name, t)] = et

            for offset in OFFSETS:

                x = t * (1 + offset / 100)

                q40 = quadrature_positive(
                    x, t, scenario, 40
                )

                q80 = quadrature_positive(
                    x, t, scenario, 80
                )

                pmc = monte_carlo_positive(
                    x, t, scenario
                )

                truth_positive = (offset >= 0)

                if truth_positive:
                    fp = 0.0
                    fn = 1 - q80
                    mc_error = 1 - pmc
                else:
                    fp = q80
                    fn = 0.0
                    mc_error = pmc

                risk = fp + fn

                se = 100 * math.sqrt(
                    risk * (1-risk) / N_MC
                )

                diff = 100 * abs(
                    mc_error - risk
                )

                qdiff = 100 * abs(q80-q40)

                z = diff / se if se > 0 else 0.0

                n_checks += 1
                max_qdiff = max(max_qdiff, qdiff)
                max_mcz = max(max_mcz, z)

                if z > 5:
                    flags += 1

                w.writerow([
                    name, t, offset, x,
                    rm, rs, 100*bias, 100*ucal,
                    100*systematic_offset,
                    100*q80,
                    100*fp,
                    100*fn,
                    100*risk,
                    100*mc_error,
                    se,
                    diff,
                    z,
                    qdiff
                ])

                if offset in [-5, 5]:

                    summary[
                        (name, t, offset)
                    ] = 100*risk

            print(
                f"T={t:.2f} | "
                f"FN(+5%)="
                f"{summary[(name,t,5)]:.3f}% | "
                f"FP(-5%)="
                f"{summary[(name,t,-5)]:.3f}% | "
                f"T50={et:.6f}",
                flush=True
            )

with effective_output.open("w", newline="") as f:

    w = csv.writer(f)

    w.writerow([
        "scenario",
        "nominal_threshold_g_kg",
        "effective_threshold_g_kg",
        "absolute_shift_g_kg",
        "relative_shift_pct"
    ])

    for (name,t),et in effective.items():

        w.writerow([
            name,
            t,
            et,
            et-t,
            100*(et/t-1)
        ])

print("\nSOURCE DECOMPOSITION SUMMARY")
print("=" * 70)

for t in THRESHOLDS:

    print(f"\nTHRESHOLD: {t:.2f} g/kg")

    for scenario in SCENARIOS[:6]:

        name = scenario[0]

        print(
            f"{name:25s} | "
            f"FN={summary[(name,t,5)]:7.3f}% | "
            f"FP={summary[(name,t,-5)]:7.3f}% | "
            f"T50={effective[(name,t)]:.6f}"
        )

print("\nNUMERICAL VALIDATION")
print("=" * 70)

print("Scenarios checked:", n_checks)
print("Maximum quadrature difference:", max_qdiff, "pp")
print("Maximum MCSE ratio:", max_mcz)
print("MC differences > 5 MCSE:", flags)

status = (
    "PASS"
    if max_qdiff < 0.001 and flags == 0
    else "REVIEW"
)

print("STATUS:", status)

print("\nSOURCE DECOMPOSITION COMPLETED")
print("Output:", output)
print("Output:", effective_output)

