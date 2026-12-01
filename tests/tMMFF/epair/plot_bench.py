#!/usr/bin/env python3
"""Agent_11 plots: bench_*.png for user visual review. Reads out_a11 npz/json artifacts."""
import os, json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

this_dir = os.path.dirname(os.path.abspath(__file__))
out_dir = os.path.join(this_dir, "out_a11")

V_LBL = dict(v0="v0 legacy", v1="v1 fused", v2="v2 split", v3="v3 sr-scale-0")
V_COL = dict(v0="#888888", v1="#d62728", v2="#1f77b4", v3="#2ca02c")

# ---- figure 1: e2e step time vs workload, per variant
tbl = json.load(open(os.path.join(out_dir, "e2e_table.json")))
rows = tbl["rows"]
# augment with the large sweep numbers parsed from npz files
extra = []
for f in sorted(os.listdir(out_dir)):
    if f.startswith("e2e_") and f.endswith(".npz"):
        z = np.load(os.path.join(out_dir, f), allow_pickle=True)
        parts = f.replace("e2e_", "").replace(".npz", "").split("_nSys")
        variant = parts[0]
        mol2nSys = parts[0]
        extra.append(dict(file=f, variant=variant, median=float(z["median"]), natoms=int(z["natoms"]), nSys=int(z["nSys"])))
# merge: use npz medians (they cover both sweeps)
data = {}
for e in extra:
    key = (e["natoms"], e["nSys"])
    data.setdefault(key, {})[e["variant"]] = e["median"]

keys = sorted(data.keys())
fig, axes = plt.subplots(1, 2, figsize=(13, 5))
ax = axes[0]
width = 0.2
xlabels = []
for i, (nat, ns) in enumerate(keys):
    d = data[(nat, ns)]
    xlabels.append(f"{nat}x{ns}")
    for j, v in enumerate(["v0", "v1", "v2", "v3"]):
        if v in d:
            ax.bar(i + j * width, d[v], width * 0.9, color=V_COL[v], label=V_LBL[v] if i == 0 else None)
ax.set_xticks([i + width * 1.5 for i in range(len(keys))])
ax.set_xticklabels(xlabels, rotation=45, ha="right", fontsize=8)
ax.set_ylabel("median step time (ms)")
ax.set_xlabel("workload: natoms/sys × nSys")
ax.set_title("End-to-end production step time (C++ host, full loop)")
ax.legend(fontsize=8)
ax.grid(axis="y", alpha=0.3)

# ---- overhead % panel
ax = axes[1]
for i, (nat, ns) in enumerate(keys):
    d = data[(nat, ns)]
    if "v0" in d:
        for j, v in enumerate(["v1", "v2", "v3"]):
            if v in d:
                ax.bar(i + j * width, 100 * (d[v] / d["v0"] - 1), width * 0.9, color=V_COL[v], label=V_LBL[v] if i == 0 else None)
ax.set_xticks([i + width * 1.5 for i in range(len(keys))])
ax.set_xticklabels(xlabels, rotation=45, ha="right", fontsize=8)
ax.set_ylabel("overhead vs v0 legacy (%)")
ax.set_xlabel("workload: natoms/sys × nSys")
ax.set_title("PN overhead vs legacy (end-to-end)")
ax.axhline(0, color="k", lw=0.5)
ax.legend(fontsize=8)
ax.grid(axis="y", alpha=0.3)
plt.tight_layout()
p1 = os.path.join(out_dir, "bench_e2e_overhead.png")
plt.savefig(p1, dpi=140)
print("wrote", p1)
plt.close()

# ---- figure 2: kernel-level pipeline breakdown (waterbox_3x3x3 and 5x5x5)
fig, axes = plt.subplots(1, 2, figsize=(13, 5))
for ax, wbx in zip(axes, ["waterbox_3x3x3", "waterbox_5x5x5"]):
    bottoms = {}
    series = {}
    for v in ["v0", "v1", "v2", "v3"]:
        f = os.path.join(out_dir, f"kevents_{v}_{wbx}_nSys1.npz")
        if not os.path.exists(f): continue
        z = np.load(f)
        parts = {}
        for k in ["cleanF", "nonbond", "nonbond_sr", "bonded", "move"]:
            if k in z and len(z[k]) > 0:
                parts[k] = float(np.median(z[k]))
        series[v] = parts
    if not series: continue
    cats = ["cleanF", "nonbond", "nonbond_sr", "bonded", "move"]
    clrs = dict(cleanF="#cccccc", nonbond="#d62728", nonbond_sr="#ff9896", bonded="#1f77b4", move="#2ca02c")
    lbls = dict(cleanF="cleanF", nonbond="nonbond real-pass", nonbond_sr="nonbond SR-gather", bonded="bonded", move="move")
    xs = list(series.keys())
    for ci, c in enumerate(cats):
        vals = [series[v].get(c, 0.0) for v in xs]
        bots = [sum(series[v].get(cc, 0.0) for cc in cats[:ci]) for v in xs]
        ax.bar(xs, vals, bottom=bots, color=clrs[c], label=lbls[c])
    for i, v in enumerate(xs):
        tot = sum(series[v].values())
        ax.text(i, tot * 1.02, f"{tot:.3f}", ha="center", fontsize=8)
    ax.set_ylabel("median kernel time (ms)")
    ax.set_title(f"kernel pipeline breakdown — {wbx} nSys=1")
    ax.legend(fontsize=8)
    ax.grid(axis="y", alpha=0.3)
plt.tight_layout()
p2 = os.path.join(out_dir, "bench_pipeline_breakdown.png")
plt.savefig(p2, dpi=140)
print("wrote", p2)
plt.close()

# ---- figure 3: scaling — nonbond kernel time vs atoms/sys (single system)
fig, ax = plt.subplots(figsize=(7, 5))
for v, lbl, col in [("v0", "v0 legacy", V_COL["v0"]), ("v1", "v1 fused", V_COL["v1"]), ("v2", "v2 split", V_COL["v2"])]:
    xs, ys = [], []
    for wbx, nat in [("waterbox_3x3x3", 135), ("waterbox_5x5x5", 625)]:
        f = os.path.join(out_dir, f"kevents_{v}_{wbx}_nSys1.npz")
        if not os.path.exists(f): continue
        z = np.load(f)
        nb = float(np.median(z["nonbond"])) + (float(np.median(z["nonbond_sr"])) if "nonbond_sr" in z and len(z["nonbond_sr"]) else 0.0)
        xs.append(nat); ys.append(nb)
    if xs:
        ax.plot(xs, ys, "o-", color=col, label=lbl)
ax.set_xlabel("atoms per system (dummy-rich water box)")
ax.set_ylabel("nonbonded kernel time (ms)")
ax.set_title("nonbonded kernel scaling (single system, GTX 1650)")
ax.legend()
ax.grid(alpha=0.3)
plt.tight_layout()
p3 = os.path.join(out_dir, "bench_kernel_scaling.png")
plt.savefig(p3, dpi=140)
print("wrote", p3)
print("PLOTS PASS")
