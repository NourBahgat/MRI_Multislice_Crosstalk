"""Stage 11a, part 1: why our phase dispersion D does not match the paper.
(a) single-slice D0 vs the rephasing-lobe area and the region the metrics use;
(b) sequence variants A-D for n = 3, with each run's own S0/D0 baseline;
(c) consistent variants repeated for n = 2 and 4.
Results: results/sens/runs (resumable), results/sens/verdicts.json, figures/sens.
Run from the project root: .venv/Scripts/python.exe -m experiments.sens_dispersion [--force]"""
import argparse
import json
import sys
import time

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from src.bloch import P
from src.metrics import REGIONS
from src.results_io import ROOT, MODES, load_paper
from src.runner import run_saved
from src.sequence import load_g_opt

sys.stdout.reconfigure(encoding="utf-8")
ap = argparse.ArgumentParser()
ap.add_argument("--force", action="store_true")
args = ap.parse_args()
RUNS = ROOT / "results" / "sens" / "runs"
FIG = ROOT / "figures" / "sens"
FIG.mkdir(parents=True, exist_ok=True)
paper = load_paper()
T0 = time.perf_counter()
G = {n: load_g_opt(n, P) for n in (2, 3, 4)}     # g_opt (rephase 0.5) is used for every variant


def run(key, n, mode=None, NS=None, gap=None, baseline=None, **sw):
    t = time.perf_counter()
    d, new = run_saved(RUNS, key, n, mode, NS, gap, G[n], P, baseline, args.force, **sw)
    print(f"    {'ran ' if new else 'skip'} {key}" + (f" ({time.perf_counter() - t:.1f} s)" if new else ""),
          flush=True)
    return d


def paper_vals(n, mode, NS, gap):
    """(mean % of S0, D/D0) from the paper's tables."""
    n_, S0, D0 = str(n), paper["S0"][str(n)], paper["D0"][str(n)]
    if gap == 0.2:
        m = paper["table1_signal_gap20"][n_][mode][str(NS)][0]
        d = paper["table2_dispersion_gap20"][n_][mode][str(NS)][0]
    else:
        m = paper["table3_signal_NS13"][n_][mode]["100"][0]
        d = paper["table4_dispersion_NS13"][n_][mode]["100"][0]
    return 100 * m / S0, d / D0


# ---------------------------------------------------------------- (a) D0 vs rephase, region
print("(a) single-slice D0 (deg), n = 3, vs rephase_frac and region; paper D0 = 1.76")
RF = np.round(np.arange(0.48, 0.56 + 1e-9, 0.01), 2)
d0 = {}
for rf in RF:
    d = run(f"reph{rf:.2f}_n3_single", 3, rephase_frac=float(rf))
    for rg in REGIONS:
        d0[rf, rg] = d["regions0"][rg][1]
print(f"\n{'rephase':>8} " + " ".join(f"{rg:>10}" for rg in REGIONS))
for rf in RF:
    print(f"{rf:8.2f} " + " ".join(f"{d0[rf, rg]:10.3f}" for rg in REGIONS))
best = sorted(d0, key=lambda k: abs(d0[k] - 1.76))[:2]
print("best 2 settings (closest to 1.76): " +
      "; ".join(f"rephase {rf:.2f} + {rg}: D0 = {d0[rf, rg]:.3f}" for rf, rg in best))

print("\n  D0 ratios n2 : n3 : n4 for the best settings (paper 2.54 : 1.76 : 2.20 = "
      f"{2.54 / 1.76:.3f} : 1 : {2.20 / 1.76:.3f})")
for rf, rg in best:
    D = {3: d0[rf, rg]}
    for n in (2, 4):
        D[n] = run(f"reph{rf:.2f}_n{n}_single", n, rephase_frac=float(rf))["regions0"][rg][1]
    print(f"  rephase {rf:.2f} + {rg}: D0 = {D[2]:.3f}, {D[3]:.3f}, {D[4]:.3f} deg -> "
          f"ratios {D[2] / D[3]:.3f} : 1 : {D[4] / D[3]:.3f}")
best_rf = float(best[0][0])

# ---------------------------------------------------------------- (b) variants
VARIANTS = {
    "A": dict(spoil=True, K=4, rephase_frac=0.5),            # defaults
    "B": dict(spoil=False, K=4, rephase_frac=0.5),           # no spoiler
    "C": dict(spoil=False, K=1, rephase_frac=0.5),           # paper Fig. 1: no spoiler, no crushers
    "D": dict(spoil=True, K=4, rephase_frac=best_rf),        # A with the best rephase_frac
}
DESC = {"A": "defaults (spoil on, K=4)", "B": "spoil off, K=4", "C": "spoil off, K=1 (paper Fig. 1)",
        "D": f"spoil on, K=4, rephase_frac {best_rf:.2f}"}
CONFIGS = [(m, 3, 0.2) for m in MODES] + [(m, 13, 0.2) for m in MODES] + [(m, 13, 1.0) for m in MODES]


def variant_runs(v, n):
    sw = VARIANTS[v]
    base = run(f"{v}_n{n}_single", n, **sw)
    return base, {c: run(f"{v}_n{n}_{c[0]}_NS{c[1]}_gap{round(c[2] * 100)}", n, *c, baseline=base, **sw)
                  for c in CONFIGS}


def evaluate(v, n):
    base, rs = variant_runs(v, n)
    rows, ok_mean, ok_dd0 = [], True, True
    for (mode, NS, gap), d in rs.items():
        S = np.array([x["S"] for x in d["per_slice"].values()])
        D = np.array([x["D"] for x in d["per_slice"].values()])
        mean, cv, dd0 = 100 * S.mean() / d["S0"], 100 * S.std(ddof=1) / S.mean(), D.mean() / d["D0"]
        pm, pdd0 = paper_vals(n, mode, NS, gap)
        ok_mean &= abs(mean - pm) < 0.5
        ok_dd0 &= dd0 > 1.4
        rows.append((mode, NS, gap, mean, pm, cv, dd0, pdd0))
    return base, rows, ok_mean and ok_dd0, ok_mean, ok_dd0


def show(v, n, base, rows, ok, ok_mean, ok_dd0):
    print(f"\n  variant {v} ({DESC[v]}), n = {n}: S0 = {base['S0']:.3f}, D0 = {base['D0']:.3f} deg "
          f"(paper D0 {paper['D0'][str(n)]})")
    print(f"  {'order':>11} {'NS':>3} {'gap':>5} {'mean %':>7} {'paper':>6} {'Δ':>6} {'CV %':>6} "
          f"{'D/D0':>6} {'paper':>6}")
    for mode, NS, gap, mean, pm, cv, dd0, pdd0 in rows:
        print(f"  {mode:>11} {NS:3d} {gap:5.0%} {mean:7.2f} {pm:6.2f} {mean - pm:+6.2f} {cv:6.2f} "
              f"{dd0:6.3f} {pdd0:6.3f}")
    print(f"  -> {'CONSISTENT' if ok else 'not consistent'} "
          f"(means within 0.5 pp: {'yes' if ok_mean else 'no'}; D/D0 > 1.4 everywhere: "
          f"{'yes' if ok_dd0 else 'no'})")


print("\n(b) variants, n = 3")
results = {}
for v in VARIANTS:
    print(f"  running variant {v} ...", flush=True)
    results[v, 3] = evaluate(v, 3)
for v in VARIANTS:
    show(v, 3, *results[v, 3])
consistent = [v for v in VARIANTS if results[v, 3][2]]
print(f"\nconsistent variants: {consistent or 'none'}")

# ---------------------------------------------------------------- (c) n = 2, 4
if consistent:
    print("\n(c) consistent variants for n = 2 and 4")
    for v in consistent:
        for n in (2, 4):
            results[v, n] = evaluate(v, n)
            show(v, n, *results[v, n])

verdicts = dict(best_settings=[dict(rephase_frac=float(rf), region=rg, D0=d0[rf, rg]) for rf, rg in best],
                variants={v: dict(desc=DESC[v], switches=VARIANTS[v],
                                  consistent={str(n): bool(results[v, n][2]) for (vv, n) in results if vv == v})
                          for v in VARIANTS},
                consistent_n3=consistent)
(ROOT / "results" / "sens" / "verdicts.json").write_text(json.dumps(verdicts, indent=1))

# ---------------------------------------------------------------- figure
fig, axs = plt.subplots(1, 2, figsize=(12, 4.5), sharey=True)
NS_ALL = (3, 5, 7, 13)
for ax, mode in zip(axs, MODES):
    ax.plot(NS_ALL, [paper_vals(3, mode, NS, 0.2)[1] for NS in NS_ALL], "ko", mfc="none",
            label="paper, gap 20 %")
    ax.plot([13.4], [paper_vals(3, mode, 13, 1.0)[1]], "k^", mfc="none", label="paper, gap 100 %")
    for i, v in enumerate(VARIANTS):
        rows = {(r[0], r[1], r[2]): r for r in results[v, 3][1]}
        ax.plot([3, 13], [rows[mode, 3, 0.2][6], rows[mode, 13, 0.2][6]], "o-", c=f"C{i}",
                label=f"{v}: {DESC[v]}")
        ax.plot([13.4], [rows[mode, 13, 1.0][6]], "^", c=f"C{i}")
    ax.axhline(1.4, ls=":", c="gray", lw=0.8)
    ax.set(title=f"n = 3, {mode}", xlabel="NS (triangles: gap 100 %, NS 13)", xticks=NS_ALL)
axs[0].set_ylabel("D / D0")
axs[0].legend(fontsize=7)
fig.tight_layout()
fig.savefig(FIG / "dispersion_variants.png", dpi=150)
print(f"\nsaved {FIG / 'dispersion_variants.png'}; total runtime {time.perf_counter() - T0:.0f} s")
