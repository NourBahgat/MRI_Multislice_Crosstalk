"""Stage 11a, part 2: why n = 2 (and the n = 4 values above 100 %) disagree with the paper.
(a) g scan for n = 2 (variant A, and variant C if sens_dispersion found it consistent);
(b) Mz diagnostic before slice 6 (sequential, NS 13, gap 20, n = 2 at g_opt);
(c) n = 4 at gap 100 %: per-slice S/S0 under A and C.
Results: results/sens/runs (resumable), figures/sens.
Run from the project root: .venv/Scripts/python.exe -m experiments.sens_n2 [--force]"""
import argparse
import json
import sys
import time

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from src.bloch import P, apply_rf
from src.pulses import sinc_pulse, g90
from src.results_io import ROOT, load_run, run_key, per_slice_arrays
from src.runner import run_saved
from src.sequence import (K, Z_MULTI, equilibrium, excite, load_g_opt, relax, slice_centres,
                          spin_echo, tile_grid, voxel_avg)

sys.stdout.reconfigure(encoding="utf-8")
ap = argparse.ArgumentParser()
ap.add_argument("--force", action="store_true")
args = ap.parse_args()
RUNS = ROOT / "results" / "sens" / "runs"
FIG = ROOT / "figures" / "sens"
FIG.mkdir(parents=True, exist_ok=True)
T0 = time.perf_counter()
SW = {"A": dict(spoil=True, K=4), "C": dict(spoil=False, K=1)}
PAPER = dict(ratio=0.9887, int20=92.73, seq20=90.26, seq100=99.43)


def run(key, n, g, mode=None, NS=None, gap=None, baseline=None, **sw):
    t = time.perf_counter()
    d, new = run_saved(RUNS, key, n, mode, NS, gap, g, P, baseline, args.force, **sw)
    if new:
        print(f"    ran {key} ({time.perf_counter() - t:.1f} s)", flush=True)
    return d


def mean_pct(d):
    _, S, _ = per_slice_arrays(d)
    return 100 * S.mean() / d["S0"]


# ---------------------------------------------------------------- (a) g scan
def g_scan(v):
    sw = SW[v]
    S0_3 = run(f"{v}_n3_single", 3, load_g_opt(3, P), **sw)["S0"]
    print(f"\n(a) g scan, n = 2, variant {v} ({sw}); n = 3 reference S0 = {S0_3:.3f}")
    print(f"{'g':>6} {'S0/S0(3)':>9} {'int 20':>7} {'seq 20':>7} {'seq 100':>8} {'RMS':>6}")
    print(f"{'paper':>6} {PAPER['ratio']:9.4f} {PAPER['int20']:7.2f} {PAPER['seq20']:7.2f} "
          f"{PAPER['seq100']:8.2f}")
    rows = []
    for g in np.round(np.arange(0.45, 0.80 + 1e-9, 0.025), 3):
        g = float(g)
        pre = f"gscan{v}_g{g:.3f}_n2"
        base = run(f"{pre}_single", 2, g, **sw)
        vals = dict(ratio=base["S0"] / S0_3,
                    int20=mean_pct(run(f"{pre}_interleaved_NS13_gap20", 2, g, "interleaved", 13, 0.2, base, **sw)),
                    seq20=mean_pct(run(f"{pre}_sequential_NS13_gap20", 2, g, "sequential", 13, 0.2, base, **sw)),
                    seq100=mean_pct(run(f"{pre}_sequential_NS13_gap100", 2, g, "sequential", 13, 1.0, base, **sw)))
        err = [100 * (vals["ratio"] - PAPER["ratio"])] + [vals[k] - PAPER[k] for k in ("int20", "seq20", "seq100")]
        rms = float(np.sqrt(np.mean(np.square(err))))
        rows.append((g, vals, rms))
        print(f"{g:6.3f} {vals['ratio']:9.4f} {vals['int20']:7.2f} {vals['seq20']:7.2f} "
              f"{vals['seq100']:8.2f} {rms:6.2f}", flush=True)
    g_best, vals, rms = min(rows, key=lambda r: r[2])
    print(f"best g for n = 2 (variant {v}): {g_best:.3f}, RMS error {rms:.2f} pp "
          "(RMS over 100 x S0 ratio, int 20, seq 20, seq 100; all in pp)")
    return rows, g_best


scans = {"A": g_scan("A")}
vfile = ROOT / "results" / "sens" / "verdicts.json"
c_ok = vfile.exists() and "C" in json.loads(vfile.read_text())["consistent_n3"]
if c_ok:
    scans["C"] = g_scan("C")
else:
    print("\nvariant C was not found consistent in sens_dispersion (or that has not run yet): "
          "no C scan")

fig, axs = plt.subplots(1, 2, figsize=(12, 4.5))
for v, (rows, gb) in scans.items():
    gs = [r[0] for r in rows]
    for key, c in (("int20", "C0"), ("seq20", "C1"), ("seq100", "C2")):
        axs[0].plot(gs, [r[1][key] for r in rows], "-" if v == "A" else "--", c=c, label=f"{v} {key}")
    axs[1].plot(gs, [r[2] for r in rows], "-o" if v == "A" else "--s", ms=3, label=f"variant {v}")
for key, c in (("int20", "C0"), ("seq20", "C1"), ("seq100", "C2")):
    axs[0].axhline(PAPER[key], c=c, ls=":", lw=0.8)
axs[0].set(xlabel="g (180 gradient / G90)", ylabel="mean S/S0 (%)",
           title="n = 2, NS 13 (dotted: paper)")
axs[1].set(xlabel="g", ylabel="RMS error vs paper (pp)", title="n = 2: RMS error over 4 values")
axs[0].legend(fontsize=7)
axs[1].legend()
fig.tight_layout()
fig.savefig(FIG / "n2_g_scan.png", dpi=150)

# ---------------------------------------------------------------- (b) Mz before slice 6
print("\n(b) n = 2, sequential, NS 13, gap 20 %, g_opt: what damages slice 6?")
n, g = 2, load_g_opt(2, P)
z, zt = Z_MULTI, tile_grid(Z_MULTI, K)
c = slice_centres(13, 0.2, P['thk'])
h = P['thk'] / 2
z6 = c[6]
in6 = np.abs(z - z6) <= h + 1e-12
plus6, minus6 = in6 & (z > z6), in6 & (z < z6)
M = equilibrium(zt.size, P)
dmz = {}
print(f"  slice 6 centre {z6 * 1e3:+.1f} mm; its +z side faces slice 5 (already acquired), "
      "its −z side faces slice 7 (not yet)")
print(f"  {'slot':>5} {'centre':>8} {'ΔMz slice 6 (+z half)':>22} {'(−z half)':>10}")
for k in range(1, 6):
    before = voxel_avg(M, K)[2]
    if k == 5:
        M5 = M.copy()                    # state before slice 5, for the 90/180 split below
    _, M = spin_echo(M, zt, n, c[k], g, P, K)
    M[0:2] = 0.0
    dmz[k] = voxel_avg(M, K)[2] - before
    print(f"  {k:5d} {c[k] * 1e3:+7.1f}mm {dmz[k][plus6].mean():22.4f} {dmz[k][minus6].mean():10.4f}")
mz6 = voxel_avg(M, K)[2]
print(f"  Mz before slice 6: mean over +z half {mz6[plus6].mean():.4f}, −z half {mz6[minus6].mean():.4f}")

# Split slice 5's effect into its 90 and its 180 (each followed by relaxation to the slot end).
shape, Tp = sinc_pulse(n, P['tau'], P['dt']), 2 * n * P['tau']
before = voxel_avg(M5, K)[2]
only90 = relax(excite(M5.copy(), zt, n, c[5], P), P['TRmin'] - Tp, P)
only180 = relax(apply_rf(M5.copy(), zt, shape, 180, 0, g * g90(P), c[5], P), P['TRmin'] - Tp, P)
for lab, Mx in (("slice 5, 90 only ", only90), ("slice 5, 180 only", only180)):
    d = voxel_avg(Mx, K)[2] - before
    print(f"  {lab}: ΔMz slice 6 +z half {d[plus6].mean():.4f}, −z half {d[minus6].mean():.4f}")

fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 4.5))
zm = z * 1e3
for k, ck in c.items():
    a1.axvspan((ck - h) * 1e3, (ck + h) * 1e3, color="0.92", zorder=0)
a1.axvspan((z6 - h) * 1e3, (z6 + h) * 1e3, color="0.75", zorder=0)
a1.plot(zm, mz6)
a1.set(xlim=(-10, 42), xlabel="z (mm)", ylabel="voxel-averaged Mz",
       title="n = 2, sequential: Mz just before slice 6 (dark band)")
for k in range(1, 6):
    a2.plot(zm, dmz[k], label=f"slot {k} (slice {k})")
a2.axvspan((z6 - h) * 1e3, (z6 + h) * 1e3, color="0.85", zorder=0)
a2.set(xlim=((z6 - 8e-3) * 1e3, (z6 + 14e-3) * 1e3), xlabel="z (mm)", ylabel="ΔMz during slot",
       title="Change in Mz caused by each earlier slot (slice 6 shaded)")
a2.legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "n2_mz_before_slice6.png", dpi=150)

# ---------------------------------------------------------------- (c) n = 4, gap 100 %
print("\n(c) n = 4, NS 13, gap 100 %: per-slice S/S0 (%) under A (core run) and C (no spoiler, no crushers)")
g4 = load_g_opt(4, P)
baseC = run("C_n4_single", 4, g4, **SW["C"])
for mode in ("interleaved", "sequential"):
    a = load_run(run_key(4, mode, 13, 1.0))
    cc = run(f"C_n4_{mode}_NS13_gap100", 4, g4, mode, 13, 1.0, baseC, **SW["C"])
    ka, Sa, _ = per_slice_arrays(a)
    kc, Sc, _ = per_slice_arrays(cc)
    print(f"  {mode}:")
    print("    A: " + " ".join(f"{100 * s / a['S0']:7.2f}" for s in Sa) + f"   max {100 * Sa.max() / a['S0']:.2f}")
    print("    C: " + " ".join(f"{100 * s / cc['S0']:7.2f}" for s in Sc) + f"   max {100 * Sc.max() / cc['S0']:.2f}")
    print(f"    slices above 100 %: A {int((Sa > a['S0']).sum())}, C {int((Sc > cc['S0']).sum())}")
print(f"\nsaved figures in {FIG}; total runtime {time.perf_counter() - T0:.0f} s")
