"""Extension E5: steady state. The core sweep is the first pass (TR 1): every slice
starts from Mz = M0. In a real scan the sequence repeats every TR, and a slice's Mz
at the start of TR i is what is left after TR i-1 (its own 90/180 plus the
neighbours' pulses, then recovery). With spoiling, Mz settles to a steady state
within a few TRs. With NS = 13 and TRmin = 35 ms, TR = 455 ms = NS * TRmin, so there
is no rest time after the last slice.
Runs: n = 2, 3, 4; NS 13; gap 20 %; both orders; n_TR = 6 (n = 3 also n_TR = 8).
Each has its own single-slice baseline with the same n_TR; TR i is normalised to the
baseline's S0 at TR i. Saved to results/ext/runs (resumable; --force recomputes).
Run: .venv/Scripts/python.exe -m experiments.ext_steady_state [--force]"""
import argparse
import sys
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from src.bloch import P
from src.ext import ROOT, run_ext, tr_slices, tr_summary
from src.metrics import summarise
from src.results_io import MODES, PULSES, load_run, run_key
from src.sequence import load_g_opt

sys.stdout.reconfigure(encoding="utf-8")
ap = argparse.ArgumentParser()
ap.add_argument("--force", action="store_true")
args = ap.parse_args()
FIG = ROOT / "figures" / "ext"
FIG.mkdir(parents=True, exist_ok=True)
NS, GAP = 13, 0.2

plan = [(n, 6) for n in PULSES] + [(3, 8)]
runs, bases = {}, {}
t_start = time.perf_counter()
for n, n_TR in plan:
    g = load_g_opt(n, P)
    bases[n, n_TR], new = run_ext(n, None, 1, None, g, P, n_TR, args.force)
    print(f"  {'done' if new else 'skip'}  {bases[n, n_TR]['key']}", flush=True)
    for m in MODES:
        runs[n, m, n_TR], new = run_ext(n, m, NS, GAP, g, P, n_TR, args.force)
        print(f"  {'done' if new else 'skip'}  {runs[n, m, n_TR]['key']}"
              f" ({runs[n, m, n_TR]['runtime_s']:.0f} s)", flush=True)
print(f"runtime this call: {time.perf_counter() - t_start:.0f} s\n")


def first_pass(n, m):
    """Summary of the core (first-pass) run, for comparison."""
    r = load_run(run_key(n, m, NS, GAP))
    per = {int(k): (v["S"], v["D"]) for k, v in r["per_slice"].items()}
    s = summarise(per, r["S0"])
    s["s1_pct"] = 100 * per[1][0] / r["S0"]
    return s


# consistency: TR 1 of these runs is the core first pass
dev = max(abs(tr_summary(runs[n, m, 6], bases[n, 6], 0)["mean_pct"] - first_pass(n, m)["mean_pct"])
          for n in PULSES for m in MODES)
print(f"TR 1 vs results/core first pass: max |mean difference| = {dev:.2e} pp\n")

print("Baseline S0 (single slice): TR 1 -> last TR (steady state), % of TR 1")
for n, n_TR in plan:
    b = [bases[n, n_TR]["per_tr"][i]["1"][0] for i in range(n_TR)]
    print(f"  n={n} n_TR={n_TR}: {100 * b[-1] / b[0]:.3f} %")
print()

hdr = (f"{'n':>2} {'order':<11} {'':<6} {'mean %':>7} {'CV %':>6} {'odd %':>7} {'even %':>7}"
       f" {'sl.1 %':>7} {'2..13 %':>8} {'D/D0':>6}")
print("Last TR (steady state, n_TR = 6) vs first pass (results/core); each normalised "
      "to its own single-slice S0")
print(hdr)
for n in PULSES:
    for m in MODES:
        for lab, s in (("first", first_pass(n, m)), ("TR 6", tr_summary(runs[n, m, 6], bases[n, 6], -1))):
            cls = (f"{s['odd_pct']:7.2f} {s['even_pct']:7.2f} {'':>7} {'':>8}" if m == "interleaved"
                   else f"{'':>7} {'':>7} {s['s1_pct']:7.2f} {s['rest_pct']:8.2f}")
            d = f"{s['D_rel']:6.3f}" if "D_rel" in s else f"{'':>6}"
            print(f"{n:2d} {m:<11} {lab:<6} {s['mean_pct']:7.2f} {s['cv_pct']:6.2f} {cls} {d}")
print()

print("Convergence, n = 3: last TR of n_TR = 6 vs n_TR = 8 (pp; CV in % points)")
for m in MODES:
    a, b = tr_summary(runs[3, m, 6], bases[3, 6], -1), tr_summary(runs[3, m, 8], bases[3, 8], -1)
    keys = ("mean_pct", "cv_pct") + (("odd_pct", "even_pct") if m == "interleaved" else ("s1_pct", "rest_pct"))
    print(f"  {m:<11} " + "  ".join(f"{k}: {b[k] - a[k]:+.4f}" for k in keys))
    dS = max(abs(tr_slices(runs[3, m, 8], -1)[k][0] / bases[3, 8]["per_tr"][-1]["1"][0]
                 - tr_slices(runs[3, m, 6], -1)[k][0] / bases[3, 6]["per_tr"][-1]["1"][0])
             for k in range(1, NS + 1))
    print(f"  {'':<11} max per-slice |difference| = {100 * dS:.4f} pp")
print()

print("Class means vs TR (% of the same TR's S0)")
for n, n_TR in plan:
    for m in MODES:
        cols = ("odd_pct", "even_pct") if m == "interleaved" else ("s1_pct", "rest_pct")
        rows = [tr_summary(runs[n, m, n_TR], bases[n, n_TR], i) for i in range(n_TR)]
        print(f"  n={n} n_TR={n_TR} {m:<11} " + " | ".join(
            "/".join(f"{r[c]:.2f}" for c in cols) for r in rows))
print()

# Figure 1: per-slice S/S0 at TR 1 vs TR 6, n = 3, both orders.
fig, axes = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
ks = np.arange(1, NS + 1)
for ax, m in zip(axes, MODES):
    for i, lab, st in ((0, "TR 1 (first pass)", "o-"), (5, "TR 6 (steady state)", "s--")):
        S0 = bases[3, 6]["per_tr"][i]["1"][0]
        per = tr_slices(runs[3, m, 6], i)
        ax.plot(ks, [100 * per[k][0] / S0 for k in ks], st, label=lab)
    ax.set_title(f"n = 3, {m}, NS 13, gap 20 %")
    ax.set_xlabel("slice number")
    ax.set_xticks(ks)
    ax.grid(alpha=0.3)
axes[0].set_ylabel("S / S0 (%), S0 = single slice at the same TR")
axes[0].legend()
fig.tight_layout()
fig.savefig(FIG / "fig_ss_per_slice_n3.png", dpi=150)

# Figure 2: class means vs TR number, n = 2, 3, 4 (n = 3 from the n_TR = 8 runs).
fig, axes = plt.subplots(1, 3, figsize=(14, 4), sharey=True)
for ax, n in zip(axes, PULSES):
    n_TR = 8 if n == 3 else 6
    trs = np.arange(1, n_TR + 1)
    for m, col, lab, st in (("interleaved", "odd_pct", "interleaved odd", "o-"),
                            ("interleaved", "even_pct", "interleaved even", "s-"),
                            ("sequential", "s1_pct", "sequential slice 1", "^--"),
                            ("sequential", "rest_pct", "sequential 2..13", "v--")):
        ax.plot(trs, [tr_summary(runs[n, m, n_TR], bases[n, n_TR], i)[col] for i in range(n_TR)],
                st, label=lab)
    ax.set_title(f"n = {n}")
    ax.set_xlabel("TR number")
    ax.set_xticks(trs)
    ax.grid(alpha=0.3)
axes[0].set_ylabel("class mean, % of S0 at the same TR")
axes[0].legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "fig_ss_class_vs_TR.png", dpi=150)
print(f"figures: {FIG / 'fig_ss_per_slice_n3.png'}, {FIG / 'fig_ss_class_vs_TR.png'}")
