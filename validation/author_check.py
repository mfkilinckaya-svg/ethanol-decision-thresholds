# Author's own check of selected results. This is NOT independent verification.
# Written by the study author with guidance from Claude (Anthropic).
# Needs IQC_lot_statistics.csv and fars_ethanol_clean.csv in the working folder;
# neither file is distributed here. Two lines that printed local IQC tables were removed.
# The simulations have no fixed seed, so the last digits change between runs.
import numpy as np
import pandas as pd
df = pd.read_csv("IQC_lot_statistics.csv")
sec = df[(df["instrument"] == "ALL") & (df["selection"] == "Accepted")]
dusuk = sec[sec["control"] == "AEC-N"]
n = dusuk["n"]
ort1 = (n * dusuk["mean"]).sum() / n.sum()
cv1 = np.sqrt(((n - 1) * dusuk["cv_pct"]**2).sum() / (n - 1).sum())
print("Dusuk:", ort1, cv1)
yuksek = sec[sec["control"] == "AEC-A"]
n = yuksek["n"]
ort2 = (n * yuksek["mean"]).sum() / n.sum()
cv2 = np.sqrt(((n - 1) * yuksek["cv_pct"]**2).sum() / (n - 1).sum())
print("yuksek:", ort2, cv2)
sd1 = ort1 * cv1 / 100
sd2 = ort2 * cv2 / 100
b2 = (sd2**2 - sd1**2) / (ort2**2 - ort1**2)
a2 = sd1**2 - b2 * ort1**2
print("a:", np.sqrt(a2), " b:", np.sqrt(b2))
for esik in [20, 50, 100, 120]:
    c = esik / 3.9457
    cv = 100 * np.sqrt(a2 + b2 * c**2) / c
    U = 2 * np.sqrt(cv**2 + 2.27**2)
    Um = 2 * np.sqrt(cv**2 + 2.27**2 + (100 * 0.041 / 1.14)**2)
    print(esik, round(cv, 2), round(U, 2), round(Um, 2))
N = 1000000
X = 126
oran = np.random.normal(1.14, 0.041, N)
kal = np.random.normal(0, 0.0227, N)
z = np.random.normal(0, 1, N)

serum = X * oran / 4.608
sd = np.sqrt(a2 + b2 * serum**2)
olcum = serum * (1 - 0.027625) * (1 + kal) + sd * z
rapor = np.round(olcum, 1)
FN = 100 * np.mean(rapor < 120 / 3.9457)
print("FN:", FN)
fars = pd.read_csv("fars_ethanol_clean.csv")
fars = fars[fars["result_type"] == "numeric"]
adet = fars["ethanol_mg_dL"].astype(float).value_counts()
print("Toplam kayit:", adet.sum())
print(adet[19], adet[20], adet[21])
FP = 0
FN = 0
for deger in [19, 20, 21]:
    X = deger * (1 + 0.01 * np.random.normal(0, 1, N))
    oran = np.random.normal(1.14, 0.041, N)
    kal = np.random.normal(0, 0.0227, N)
    z = np.random.normal(0, 1, N)
    serum = X * oran / 4.608
    sd = np.sqrt (a2+b2* serum **2)
    olcum = serum * (1 - 0.027625) * (1 + kal) + sd * z
    pozitif = np.round(olcum, 1) >= 20 / 3.9457
    ust = X >= 20
    FP = FP + adet[deger] * np.mean(pozitif & ~ust)
    FN = FN + adet[deger] * np.mean(~pozitif & ust)
print("S8 FP:", 100 * FP / 981, " FN:", 100 * FN / 981)