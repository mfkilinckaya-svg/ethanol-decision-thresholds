"""Audit module-specific IQC precision without publishing the underlying IQC data.

Input is the local IQC_lot_statistics.csv produced by the original project.
No patient-level data are read. Results are written to results/tables.
"""

import argparse
import csv
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "data/Hjelset/IQC_lot_statistics.csv"
OUTPUT = ROOT / "results/tables/module_precision_audit.csv"
FACTOR = 0.0374
THRESHOLDS = (20/105.5, 50/105.5, 100/105.5, 120/105.5)


def pooled_level(rows):
    n = sum(int(r["n"]) for r in rows)
    mean = sum(int(r["n"]) * float(r["mean"]) for r in rows) / n
    cv = math.sqrt(
        sum((int(r["n"]) - 1) * float(r["cv_pct"]) ** 2 for r in rows)
        / sum(int(r["n"]) - 1 for r in rows)
    )
    return n, mean, cv


def model(levels):
    c1, v1 = levels["AEC-N"][1:]
    c2, v2 = levels["AEC-A"][1:]
    s1, s2 = c1 * v1 / 100, c2 * v2 / 100
    b2 = (s2 * s2 - s1 * s1) / (c2 * c2 - c1 * c1)
    a2 = s1 * s1 - b2 * c1 * c1
    if min(a2, b2) < 0:
        raise ValueError("The two-level SD model has a negative variance component")
    return math.sqrt(a2), math.sqrt(b2)


def audit(rows):
    accepted = [r for r in rows if r["selection"] == "Accepted"]
    instruments = sorted({r["instrument"] for r in accepted if r["instrument"] != "ALL"})
    if len(instruments) != 2:
        raise ValueError(f"Expected two modules; found {instruments}")
    report = []
    for control in ("AEC-N", "AEC-A"):
        lots = sorted({r["control_lot"] for r in accepted if r["control"] == control})
        for lot in lots:
            subset = [r for r in accepted if r["control"] == control and r["control_lot"] == lot]
            combined = next(r for r in subset if r["instrument"] == "ALL")
            modules = [r for r in subset if r["instrument"] in instruments]
            if len(modules) != 2:
                raise ValueError(f"Missing module summary for {control}, lot {lot}")
            n = sum(int(r["n"]) for r in modules)
            mean = sum(int(r["n"]) * float(r["mean"]) for r in modules) / n
            within_ss = sum((int(r["n"]) - 1) * float(r["sd"]) ** 2 for r in modules)
            between_ss = sum(int(r["n"]) * (float(r["mean"]) - mean) ** 2 for r in modules)
            total_ss = (n - 1) * float(combined["sd"]) ** 2
            if n != int(combined["n"]) or not math.isclose(
                total_ss, within_ss + between_ss, rel_tol=1e-9, abs_tol=1e-8
            ):
                raise ValueError(f"Combined SD does not reconstruct for {control}, lot {lot}")
            report.append({
                "control": control,
                "lot": lot,
                "n": n,
                "module_1": instruments[0],
                "module_1_n": modules[0]["n"],
                "module_1_mean": modules[0]["mean"],
                "module_1_cv_pct": modules[0]["cv_pct"],
                "module_2": instruments[1],
                "module_2_n": modules[1]["n"],
                "module_2_mean": modules[1]["mean"],
                "module_2_cv_pct": modules[1]["cv_pct"],
                "combined_cv_pct": combined["cv_pct"],
                "between_module_ss_fraction_pct": 100 * between_ss / total_ss,
            })
    levels = {}
    for instrument in ("ALL", *instruments):
        levels[instrument] = {
            control: pooled_level([
                r for r in accepted if r["instrument"] == instrument and r["control"] == control
            ])
            for control in ("AEC-N", "AEC-A")
        }
    return report, {instrument: model(levels[instrument]) for instrument in levels}, levels


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, default=INPUT)
    parser.add_argument("--output", type=Path, default=OUTPUT)
    args = parser.parse_args()
    with args.input.open(newline="") as f:
        report, models, levels = audit(list(csv.DictReader(f)))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(report[0]))
        writer.writeheader()
        writer.writerows(report)
    for instrument, (a, b) in models.items():
        print(instrument, "a =", round(a, 6), "mmol/L; b =", round(b, 6))
        print(" pooled levels:", levels[instrument])
        print(" threshold CVs:", {
            t: round(100 * math.hypot(a, b * t / FACTOR) / (t / FACTOR), 3)
            for t in THRESHOLDS
        })
    print("Lot audit:", args.output)


if __name__ == "__main__":
    main()
