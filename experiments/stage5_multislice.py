"""Stage 5: multislice crosstalk. n = 3, 20 % gap, NS = 13, sequential order, first pass.
Run from the project root: .venv/Scripts/python.exe -m experiments.stage5_multislice"""
import time
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from src.bloch import P
from src.sequence import load_g_opt, run_multislice

N, NS, GAP, MODE = 3, 13, 0.2, "sequential"
g = load_g_opt(N, P)
fig_dir = Path(__file__).resolve().parent.parent / "figures"

# Reference: one slice alone on the same grid (no neighbours, so no crosstalk).
ref = run_multislice(1, GAP, N, MODE, g, P)
S0 = ref["per_tr"][0][1][0]
prof0 = ref["profiles"][1]

t0 = time.perf_counter()
r = run_multislice(NS, GAP, N, MODE, g, P, snapshot_before=True)
runtime = time.perf_counter() - t0

print(f"n = {N}, g = {g}, gap = {GAP:.0%}, NS = {NS}, {MODE}, first pass; S0 = {S0:.4f}")
print(f"{'slice':>5} {'z (mm)':>7} {'S/S0 (%)':>9} {'D (deg)':>8}")
for k in range(1, NS + 1):
    S, D = r["per_tr"][0][k]
    print(f"{k:5d} {r['centres'][k] * 1e3:7.1f} {100 * S / S0:9.3f} {D:8.3f}")
print(f"runtime: {runtime:.1f} s ({runtime / NS:.2f} s per slice)")

zm, h = r["z"] * 1e3, P['thk'] / 2 * 1e3
cz = {k: c * 1e3 for k, c in r["centres"].items()}


def shade_slices(ax, ytext):
    for k, c in cz.items():
        ax.axvspan(c - h, c + h, color="0.9", zorder=0)
        ax.text(c, ytext, str(k), ha="center", va="bottom", fontsize=8)


# Mz just before slices 6 and 7: earlier slices are partly recovered (deep dents),
# and the previous slice's pulses have cut notches into the next slice's edge.
fig, ax = plt.subplots(figsize=(11, 4.5))
shade_slices(ax, 1.02)
ax.plot(zm, r["mz_before"][6], label="before slice 6")
ax.plot(zm, r["mz_before"][7], "--", label="before slice 7")
ymin = min(r["mz_before"][6].min(), r["mz_before"][7].min()) - 0.05
ax.set(xlim=(-42, 42), ylim=(ymin, 1.1), xlabel="z (mm)", ylabel="voxel-averaged Mz",
       title=f"Mz before slices 6 and 7 (n = {N}, gap {GAP:.0%}, {MODE})")
ax.legend(loc="lower left")
fig.tight_layout()
fig.savefig(fig_dir / "stage5_mz_dents.png", dpi=150)

# Echo profiles: slice 1 sees fresh magnetisation; the others lose signal at the
# edge facing the previously excited neighbour.
fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 4.5), gridspec_kw=dict(width_ratios=[2, 1]))
shade_slices(a1, 0.87)
for k in range(1, NS + 1):
    a1.plot(zm, r["profiles"][k], c="C3" if k == 1 else "C0", lw=1,
            label="slice 1" if k == 1 else ("slices 2-13" if k == 2 else None))
a1.set(xlim=(-42, 42), ylim=(0, 0.95), xlabel="z (mm)", ylabel="echo |Mxy|",
       title="All 13 echo profiles")
a1.legend(loc="lower left")
c6 = r["centres"][6]
a2.axvspan(-h, h, color="0.9")
a2.plot(zm, prof0, c="gray", label="single slice")
a2.plot(zm - c6 * 1e3, r["profiles"][6], c="C0", label="slice 6 (multislice)")
a2.set(xlim=(-5, 5), xlabel="z - z_6 (mm)", title="Slice 6 vs single slice")
a2.legend(loc="lower center", fontsize=8)
fig.tight_layout()
fig.savefig(fig_dir / "stage5_profiles.png", dpi=150)
print("saved figures/stage5_mz_dents.png, figures/stage5_profiles.png")
