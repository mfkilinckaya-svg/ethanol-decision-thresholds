"""Additional sensitivity analyses requested during review (Tables S7-S9).

1. Uncertainty in the FARS starting concentrations (+-5% bands).
2. Direct whole blood measurement vs fixed vs probabilistic conversion.
3. Pointwise errors using module-specific precision.
Concentrations are whole blood mg/dL. Requires script 01 and the FARS and IQC inputs.
"""
import csv, math
from collections import Counter
from pathlib import Path
import numpy as np

BASE = Path(__file__).resolve().parents[1]
OUT = BASE / "results/tables"
T = (20, 50, 100, 120)
FACTOR, MOLAR, DENS = 0.0374, 4.608, 105.5
R0, R1, R_SD, U_CAL, EQA = MOLAR / (DENS * FACTOR), 1.14, 0.041, 0.0227, -0.027625
z = np.linspace(-8, 8, 1601); w = np.exp(-z * z / 2); w /= w.sum()
_erfc = np.vectorize(math.erfc)

def cdf(x): return 0.5 * _erfc(-x / math.sqrt(2))

def solve(c1, s1, c2, s2):
    b2 = (s2**2 - s1**2) / (c2**2 - c1**2)
    return s1**2 - b2 * c1**2, b2

with (OUT / "precision_at_thresholds.csv").open() as f: p = list(csv.DictReader(f))
A2, B2 = solve(float(p[0]["serum_mmol_L"]), float(p[0]["sd_mmol_L"]), float(p[-1]["serum_mmol_L"]), float(p[-1]["sd_mmol_L"]))

def cut_serum(x): return math.ceil(x * 10 - 1e-10) / 10 - 0.05
def cut(t): return cut_serum(t / DENS / FACTOR)

def positive(X, c, mean, rsd, bias, ab=None):
    a2, b2 = ab or (A2, B2)
    s = X * (mean + rsd * z) / MOLAR; mu = s * (1 + bias)
    return float((w * cdf((mu - c) / np.sqrt(a2 + b2 * s**2 + (mu * U_CAL)**2))).sum())

MODELS = {"B": (R0, R_SD, 0.0), "D": (R1, R_SD, EQA)}

def write(name, header, rows):
    with (OUT / name).open("w", newline="") as f:
        c = csv.writer(f); c.writerow(header); c.writerows(rows)

with (BASE / "data/FARS/fars_ethanol_clean.csv").open(encoding="utf-8-sig") as f:
    counts = Counter(float(r["ethanol_mg_dL"]) for r in csv.DictReader(f) if r["result_type"] == "numeric")
rows = []
g = np.linspace(-6, 6, 1200); gw = np.exp(-g * g / 2); gw /= gw.sum()
for m, a in MODELS.items():
    for t in T:
        band = {x: k for x, k in counts.items() if abs(x - t) <= 0.05 * t + 1e-9}; n = sum(band.values())
        for u in (0.0, 0.01, 0.02, 0.05):
            fp = fn = 0.0
            for x, k in band.items():
                for gi, wi in (zip(g, gw) if u else ((0.0, 1.0),)):
                    X = x * (1 + u * gi); q = positive(X, cut(t), *a)
                    if X >= t: fn += k * wi * (1 - q)
                    else: fp += k * wi * q
            rows.append([m, t, 100 * u, n, 100 * fp / n, 100 * fn / n, 100 * (fp + fn) / n])
write("starting_value_uncertainty.csv", ["model", "threshold_mg_dL", "start_sd_pct", "n", "fp_pct", "fn_pct", "total_pct"], rows)

rows = []
for t in T:
    s = t * R1 / MOLAR; cv = math.sqrt(A2 + B2 * s * s) / s
    u = math.sqrt(cv**2 + U_CAL**2 + (R_SD / R1)**2)
    c50, up, low = (cut_serum(t * k * R1 / MOLAR) for k in (1, 1 + 1.645 * u, 1 - 1.645 * u))
    lo, hi = 0.95 * t, 1.05 * t
    for name, c, mean, sd in (("direct", cut(t), R0, 0.0), ("fixed_factor", cut(t), R1, R_SD), ("probabilistic_50", c50, R1, R_SD)):
        rows.append([t, name, 100 * positive(lo, c, mean, sd, 0), 100 * (1 - positive(hi, c, mean, sd, 0)), 0, 0])
    P = lambda X, c: 100 * positive(X, c, R1, R_SD, 0)
    rows.append([t, "probabilistic_95", P(lo, up), 100 - P(hi, low), P(lo, low) - P(lo, up), P(hi, low) - P(hi, up)])
write("conversion_approaches.csv", ["threshold_mg_dL", "approach", "fp_pct_5_below", "fn_pct_5_above", "indeterminate_pct_5_below", "indeterminate_pct_5_above"], rows)

with (BASE / "data/Hjelset/IQC_lot_statistics.csv").open(encoding="utf-8-sig") as f:
    iqc = [r for r in csv.DictReader(f) if r["selection"] == "Accepted" and r["instrument"] != "ALL"]
rows = []
for i, ins in enumerate(sorted({r["instrument"] for r in iqc}), 1):
    lev = []
    for ctl in ("AEC-N", "AEC-A"):
        q = [r for r in iqc if r["instrument"] == ins and r["control"] == ctl]
        n = [int(r["n"]) for r in q]; mean = sum(a * float(r["mean"]) for a, r in zip(n, q)) / sum(n)
        cv = math.sqrt(sum((a - 1) * float(r["cv_pct"])**2 for a, r in zip(n, q)) / sum(a - 1 for a in n))
        lev += [mean, mean * cv / 100]
    ab = solve(*lev)
    for m, a in MODELS.items():
        for t in T:
            c = t / DENS / FACTOR
            rows.append([i, m, t, math.sqrt(ab[0]), math.sqrt(ab[1]), 100 * math.sqrt(ab[0] + ab[1] * c * c) / c, 100 * positive(0.95 * t, cut(t), *a, ab), 100 * (1 - positive(1.05 * t, cut(t), *a, ab))])
write("module_pointwise.csv", ["module", "model", "threshold_mg_dL", "a_mmol_L", "b", "cv_pct", "fp_pct_5_below", "fn_pct_5_above"], rows)
print("Additional sensitivity analyses written")
