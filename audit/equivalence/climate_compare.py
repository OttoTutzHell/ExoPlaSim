"""Climate-level equivalence: old code {A, D} vs new code {C, B}.
Usage: climate_compare.py RUNSDIR NYEARS_AVG SUFFIX
All four builds start from the same state and differ only by rounding (A: old code/old flags,
D: old code/new flags, C: new code/old flags, B: new code/new flags), so after a few weeks they are
an ensemble of chaotic trajectories. A code bug shows up as the new-code pair separating from the
old-code pair by more than the members differ within a pair. Reuses stats() from audit/scripts/compare.py.

Per quantity: between = |mean(C,B) - mean(A,D)|, within = max(|A-D|, |C-B|), ratio = between/within.
Ratio well above ~2 on several quantities at once would be a red flag; isolated ratios of 1-3 are
expected from 2+2 members by chance. Also prints the RMS difference of the annual-mean surface
temperature map for every pair."""
import sys, itertools, numpy as np
import os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts"))
import compare as cmp

runs, ny, suf = sys.argv[1], int(sys.argv[2]), sys.argv[3]
names = ["A", "D", "C", "B"]
data = {n: cmp.load(f"{runs}/{n}_{suf}", ny) for n in names}
st = {n: cmp.stats(*data[n][:3], 900.0) for n in names}
keys = [k for k in st["A"] if all(k in st[n] for n in names)]

print(f"years averaged per run: {[data[n][3] for n in names]}")
print("| quantity | A | D | C | B | between | within | ratio |\n|---|---|---|---|---|---|---|---|")
flags = []
for k in keys:
    v = {n: st[n][k] for n in names}
    between = abs((v["C"] + v["B"]) / 2 - (v["A"] + v["D"]) / 2)
    within = max(abs(v["A"] - v["D"]), abs(v["C"] - v["B"]))
    ratio = between / within if within > 0 else (0.0 if between == 0 else np.inf)
    if ratio > 2: flags.append(k)
    print(f"| {k} | " + " | ".join(f"{v[n]:.4g}" for n in names) + f" | {between:.3g} | {within:.3g} | {ratio:.2f} |")
print(f"\nquantities with ratio > 2: {len(flags)} of {len(keys)}: {flags}")

lat = data["A"][0]; w = np.cos(np.radians(lat))[:, None] * np.ones_like(data["A"][2]["ts"])
print("\nRMS difference of annual-mean T_s map (K), area-weighted:")
for a, b in itertools.combinations(names, 2):
    d = data[a][2]["ts"] - data[b][2]["ts"]
    print(f"  {a}-{b}: {np.sqrt((d * d * w).sum() / w.sum()):.4f}")
