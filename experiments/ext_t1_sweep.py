"""Extension E6: T1 sweep. Crosstalk damage is a partly saturated Mz that has to
recover before the slice is excited. The time available is set by the order:
  sequential: slice k follows slice k-1 after one slot, TRmin = 35 ms;
  interleaved: even slice k follows its neighbours k+1 and k-1 after 6 and 7 slots
  (210 and 245 ms; odd slices go first and see no earlier neighbour).
Recovery after a time t is 1 - exp(-t/T1), so the longer T1, the more damage remains.
Runs: n = 3, NS 13, gap 20 %, both orders, first pass; T1 = 400 ... 4000 ms; T2 fixed
at 101 ms; g = the gray-matter g_opt (a property of the pulse, not the tissue).
Each run has its own single-slice baseline with the same T1. Optional steady-state
part (n_TR = 6) for T1 = 400, 809, 2000, 4000 ms; --no-steady skips it.
Saved to results/ext/runs (resumable; --force recomputes).
Run: .venv/Scripts/python.exe -m experiments.ext_t1_sweep [--force] [--no-steady]"""
import argparse
import sys
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np

from src.bloch import P
from src.ext import ROOT, run_ext, tr_summary
from src.results_io import MODES
from src.sequence import load_g_opt

sys.stdout.reconfigure(encoding="utf-8")
ap = argparse.ArgumentParser()
ap.add_argument("--force", action="store_true")
ap.add_argument("--no-steady", action="store_true")
args = ap.parse_args()
FIG = ROOT / "figures" / "ext"
FIG.mkdir(parents=True, exist_ok=True)
N, NS, GAP = 3, 13, 0.2
T1S = (400, 600, 809, 1000, 1200, 1400, 1600, 2000, 2500, 3000, 3500, 4000)   # ms
T1S_SS = (400, 809, 2000, 4000)
G = load_g_opt(N, P)            # gray-matter pulse setting, kept for every T1


def sweep(t1s, n_TR):
    out = {}
    for T1 in t1s:
        Pt = dict(P, T1=T1 / 1000)
        b, new = run_ext(N, None, 1, None, G, Pt, n_TR, args.force)
        print(f"  {'done' if new else 'skip'}  {b['key']}", flush=True)
        for m in MODES:
            r, new = run_ext(N, m, NS, GAP, G, Pt, n_TR, args.force)
            print(f"  {'done' if new else 'skip'}  {r['key']} ({r['runtime_s']:.0f} s)", flush=True)
            out[T1, m] = tr_summary(r, b, -1)
    return out


def crossing(t1s, res):
    """T1 values where the interleaved and sequential means cross (log-T1 interpolation)."""
    d = np.array([res[t, "interleaved"]["mean_pct"] - res[t, "sequential"]["mean_pct"] for t in t1s])
    x = np.log(np.array(t1s, float))
    return [float(np.exp(x[i] - d[i] * (x[i + 1] - x[i]) / (d[i + 1] - d[i])))
            for i in range(len(d) - 1) if d[i] * d[i + 1] < 0]


def table(t1s, res, title):
    print(title)
    print(f"{'T1 ms':>6} {'mean int':>8} {'mean seq':>8} {'CV int':>7} {'CV seq':>7}"
          f" {'int even':>8} {'seq 2..13':>9} {'D/D0 i/s':>11} {'rec35':>6} {'rec210':>6} {'rec245':>6}")
    for t in t1s:
        i, s = res[t, "interleaved"], res[t, "sequential"]
        rec = [100 * (1 - np.exp(-x / t)) for x in (35, 210, 245)]
        print(f"{t:6d} {i['mean_pct']:8.2f} {s['mean_pct']:8.2f} {i['cv_pct']:7.2f} {s['cv_pct']:7.2f}"
              f" {i['even_pct']:8.2f} {s['rest_pct']:9.2f} {i['D_rel']:5.3f}/{s['D_rel']:5.3f}"
              f" {rec[0]:6.1f} {rec[1]:6.1f} {rec[2]:6.1f}")
    cr = crossing(t1s, res)
    print("interleaved and sequential means cross at T1 = "
          + (", ".join(f"{c:.0f} ms" for c in cr) if cr else "(no crossing in this range)"))
    print("(rec35/210/245 = 1 - exp(-t/T1) in %; all signals % of the single slice at the same T1)\n")
    return cr


t0 = time.perf_counter()
fp = sweep(T1S, 1)
ss = None if args.no_steady else sweep(T1S_SS, 6)
print(f"runtime this call: {time.perf_counter() - t0:.0f} s\n")
cr = table(T1S, fp, "First pass (n_TR = 1), n = 3, NS 13, gap 20 %")
cr_ss = table(T1S_SS, ss, "Steady state (TR 6), n = 3, NS 13, gap 20 %") if ss else []

fig, axes = plt.subplots(1, 2, figsize=(12, 4.3))
for ax, col, lab in ((axes[0], "mean_pct", "mean S / S0 (%)"), (axes[1], "cv_pct", "CV (%)")):
    for m, c in zip(MODES, ("C0", "C1")):
        ax.plot(T1S, [fp[t, m][col] for t in T1S], "o-", color=c, label=f"{m}, first pass")
        if ss:
            ax.plot(T1S_SS, [ss[t, m][col] for t in T1S_SS], "s--", color=c, mfc="none",
                    label=f"{m}, steady state (TR 6)")
    ax.axvline(809, color="gray", ls=":", label="T1 = 809 ms (gray matter)")
    for c in cr:
        ax.axvline(c, color="k", ls="-.", lw=0.8, label=f"means cross, first pass ({c:.0f} ms)")
    ax.set_xscale("log")
    ax.set_xticks(T1S_SS + (1000,))
    ax.set_xticklabels([str(t) for t in T1S_SS + (1000,)])
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xlabel("T1 (ms), log scale")
    ax.set_ylabel(lab)
    ax.grid(alpha=0.3, which="both")
axes[0].set_title("n = 3, NS 13, gap 20 %: mean signal")
axes[1].set_title("slice-to-slice non-uniformity")
axes[0].legend(fontsize=7)
fig.tight_layout()
fig.savefig(FIG / "fig_t1_sweep.png", dpi=150)
print(f"figure: {FIG / 'fig_t1_sweep.png'}")
