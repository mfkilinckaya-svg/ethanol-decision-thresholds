import csv
import math
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
OUT = BASE / "results/tables"

U_CAL = 2.27
K = 2
R_MEAN = 1.14
R_SD = 0.041
CV_MATRIX = 100*R_SD/R_MEAN

# External quality assessment inputs are not distributed. Columns:
# year, round, sample, deviation_pct, peer_group_cv_pct, peer_group_n
with (BASE / "data/EQA/eqa_deviations.csv").open(encoding="utf-8-sig") as f:
    EQA = [
        (int(r["year"]), int(r["round"]), r["sample"], float(r["deviation_pct"]),
         float(r["peer_group_cv_pct"]), int(r["peer_group_n"]))
        for r in csv.DictReader(f)
    ]

def eqastats(rows):

    deviations = [r[3] for r in rows]

    mean_bias = sum(deviations)/len(rows)

    rms_bias = math.sqrt(
        sum(x*x for x in deviations)/len(rows)
    )

    sem = [
        r[4]/math.sqrt(r[5])
        for r in rows
    ]

    # Arithmetic mean of relative SEM estimates
    u_cref = sum(sem)/len(sem)

    return mean_bias,rms_bias,u_cref

periods = {
    "2026_primary": [
        r for r in EQA if r[0]==2026
    ],
    "2025_2026_sensitivity": EQA
}

with (OUT/"precision_at_thresholds.csv").open() as f:
    precision = list(csv.DictReader(f))

print("ETHANOL-MC V0.6")
print("="*65)

print("Combined calibrator uncertainty:", U_CAL, "%")
print("Matrix ratio CV:", round(CV_MATRIX,4), "%")

eqa_file = OUT/"eqa_uncertainty_summary.csv"

with eqa_file.open("w",newline="") as f:

    w = csv.writer(f)

    w.writerow([
        "period",
        "n",
        "mean_signed_deviation_pct",
        "rms_deviation_pct",
        "mean_estimated_peer_sem_pct"
    ])

    for period,rows in periods.items():

        mean_bias,rms_bias,u_cref = eqastats(rows)

        w.writerow([
            period,len(rows),
            mean_bias,rms_bias,u_cref
        ])

        print("\nEQA PERIOD:",period)
        print("N:",len(rows))
        print("Mean deviation:",round(mean_bias,4))
        print("RMS deviation:",round(rms_bias,4))
        print("Estimated target SEM:",round(u_cref,4))

output = OUT/"uncertainty_models.csv"

with output.open("w",newline="") as f:

    w = csv.writer(f)

    w.writerow([
        "eqa_period",
        "model",
        "threshold_g_kg",
        "serum_mmol_L",
        "u_rw_pct",
        "u_cal_included_pct",
        "rms_peer_deviation_included_pct",
        "u_cref_included_pct",
        "standard_analytical_mu_pct",
        "expanded_analytical_mu_pct",
        "matrix_cv_pct",
        "expanded_with_matrix_pct",
        "analytical_guard_g_kg",
        "matrix_guard_g_kg",
        "below_low_iqc"
    ])

    for period,rows in periods.items():

        mean_bias,rms_bias,u_cref = eqastats(rows)

        print("\nUNCERTAINTY MODELS:",period)

        for r in precision:

            t = float(r["threshold_g_kg"])
            c = float(r["serum_mmol_L"])
            rw = float(r["cv_pct"])

            models = [
                ("Precision_only",0,0,0),
                ("ISO_20914",U_CAL,0,0),
                ("ISO_plus_RMS_peer_deviation",
                 U_CAL,rms_bias,0),
                ("Nordtest_RMS_peer",
                 0,rms_bias,u_cref)
            ]

            for model,cal,bias,ref in models:

                uc = math.sqrt(
                    rw**2+cal**2+bias**2+ref**2
                )

                U = K*uc

                U_matrix = K*math.sqrt(
                    uc**2+CV_MATRIX**2
                )

                guard = t*U/100
                guard_matrix = t*U_matrix/100

                w.writerow([
                    period,model,t,c,rw,
                    cal,bias,ref,
                    uc,U,CV_MATRIX,U_matrix,
                    guard,guard_matrix,
                    r["below_low_iqc"]
                ])

                print(
                    f"T={t:.2f} | "
                    f"{model:28s} | "
                    f"U={U:.3f}% | "
                    f"U+matrix={U_matrix:.3f}%"
                )

print("\nUNCERTAINTY MODEL ANALYSIS COMPLETED")
print("Output:",output)
print("EQA summary:",eqa_file)

