"""One g180 rule for all pulses: scan the FWHM fraction of the rule
(largest g with echo FWHM >= frac * f90; coarse step 0.025, refined to 0.005) and compare
the NS 13 multislice means with the paper. The best rule's g values are stored as
"paper_fit_rule" in results/g180.json (g_opt is not changed).
Run from the project root: .venv/Scripts/python.exe -m experiments.rule_scan [--force]"""
import argparse
import sys
import time

import numpy as np

from src.bloch import P
from src.results_io import ROOT, load_paper, per_slice_arrays
from src.runner import run_saved
from src.sequence import g180_settings, optimise_g180, read_g180, write_g180

sys.stdout.reconfigure(encoding="utf-8")
ap = argparse.ArgumentParser()
ap.add_argument("--force", action="store_true")
args = ap.parse_args()
RUNS = ROOT / "results" / "rule" / "runs"
FRACS = (0.90, 0.91, 0.92, 0.93, 0.94, 0.95)
CELLS = (("interleaved", 0.2), ("sequential", 0.2), ("sequential", 1.0))
paper = load_paper()
T0 = time.perf_counter()


def paper_mean(n, mode, gap):
    if gap == 0.2:
        m = paper["table1_signal_gap20"][str(n)][mode]["13"][0]
    else:
        m = paper["table3_signal_NS13"][str(n)][mode]["100"][0]
    return 100 * m / paper["S0"][str(n)]


# g for each pulse and fraction (echo FWHMs cached, so the frac scan costs little)
G = {}
for n in (2, 3, 4):
    cache = {}
    t = time.perf_counter()
    for frac in FRACS:
        G[frac, n] = optimise_g180(n, P, frac=frac, refine=0.005, cache=cache)[0]
    print(f"g scan n = {n}: {len(cache)} echo FWHMs, {time.perf_counter() - t:.0f} s", flush=True)


def means(n, g):
    """NS 13 means (% of own S0) for the three cells; runs keyed by g, so shared between fracs."""
    pre = f"n{n}_g{g:.3f}"
    base, new = run_saved(RUNS, f"{pre}_single", n, None, None, None, g, P, None, args.force)
    out = []
    for mode, gap in CELLS:
        d, new = run_saved(RUNS, f"{pre}_{mode}_NS13_gap{round(gap * 100)}", n, mode, 13, gap, g, P,
                           base, args.force)
        if new:
            print(f"    ran {d['key']} ({d['runtime_s']:.1f} s)", flush=True)
        _, S, _ = per_slice_arrays(d)
        out.append(100 * S.mean() / d["S0"])
    return out


rows = []
for frac in FRACS:
    vals, errs = {}, []
    for n in (2, 3, 4):
        vals[n] = means(n, G[frac, n])
        errs += [v - paper_mean(n, m, gap) for v, (m, gap) in zip(vals[n], CELLS)]
    rows.append((frac, vals, float(np.sqrt(np.mean(np.square(errs))))))

print("\nNS 13 means (% of S0): int 20 / seq 20 / seq 100; RMS over all 9 values vs paper (pp)")
print(f"{'frac':>5} {'g2':>6} {'g3':>6} {'g4':>6} | {'n = 2':>20} | {'n = 3':>20} | {'n = 4':>20} | {'RMS':>5}")
print(f"{'paper':>26} | " + " | ".join(
    " ".join(f"{paper_mean(n, m, gap):6.2f}" for m, gap in CELLS) for n in (2, 3, 4)) + " |")
for frac, vals, rms in rows:
    print(f"{frac:5.2f} {G[frac, 2]:6.3f} {G[frac, 3]:6.3f} {G[frac, 4]:6.3f} | " +
          " | ".join(" ".join(f"{v:6.2f}" for v in vals[n]) for n in (2, 3, 4)) + f" | {rms:5.2f}")
best_frac, best_vals, best_rms = min(rows, key=lambda r: r[2])
print(f"\nbest rule: frac = {best_frac:.2f} (RMS {best_rms:.2f} pp); g = " +
      ", ".join(f"n{n} {G[best_frac, n]:.3f}" for n in (2, 3, 4)))

d = read_g180()
d["paper_fit_rule"] = dict(
    frac=best_frac, rms_pp=round(best_rms, 4), refine=0.005,
    g={str(n): G[best_frac, n] for n in (2, 3, 4)},
    rule=f"largest g with echo FWHM >= frac * f90, coarse step 0.025 refined to 0.005; frac chosen "
         f"from {list(FRACS)} by RMS over the 9 NS 13 means vs the paper",
    scan={f"{f:.2f}": dict(g={str(n): G[f, n] for n in (2, 3, 4)}, rms_pp=round(r, 4))
          for f, _, r in rows},
    settings={k: v for k, v in g180_settings(3, P, frac=best_frac).items() if k != "n"})
write_g180(d)
print(f"saved paper_fit_rule to results/g180.json; total runtime {time.perf_counter() - T0:.0f} s")
