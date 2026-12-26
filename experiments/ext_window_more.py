"""Hamming window, three follow-up experiments (all NS = 13, gap 20 %):
  steady   Hamming on both pulses, n_TR = 6 (steady state), g = same_width of ext_window
  only180  plain 90 + Hamming 180, first pass, with two choices of g:
             only180        g re-chosen for the same echo FWHM as the plain sinc (step 0.005)
             only180_gboth  the g of the both-Hamming same_width set, so only the 90 differs
  decomp   Hamming on both pulses; the target's neighbours play only their 90 or only their 180
           (targets as in ext_decomposition: slice 7 sequential, slice 6 interleaved)
Compared with the saved runs: results/core, results/ext/runs, results/ext/decomp and the
same_width set of experiments.ext_window (run that first). Finished runs are skipped.
Results: results/ext/window/more_n<n>.json and more.md; figure: figures/ext/window_more.png
Run from the project root:
  .venv/Scripts/python.exe -m experiments.ext_window_more [--n N] [--plot]"""
import argparse
import json
import sys
import time

import numpy as np

from src.bloch import P
from src.ext import EXT_RUNS, ext_key
from src.metrics import fwhm
from src.results_io import MODES, PULSES, ROOT, run_key
from src.runner import git_state
from src.sequence import (K, Z_GRID, equilibrium, run_multislice, spin_echo, tile_grid,
                          voxel_avg)
from experiments.ext_window import FIG, OUT, W, choose_g, get, save_json, stats

N_TR = 6
TARGET = {"sequential": 7, "interleaved": 6}


def load(n):
    path = OUT / f"more_n{n}.json"
    return json.loads(path.read_text()) if path.exists() else dict(g={}, runs={})


def width180(n, g):
    """Echo FWHM (m) of a single slice with a plain 90 and a Hamming 180."""
    zt = tile_grid(Z_GRID, K)
    M = voxel_avg(spin_echo(equilibrium(zt.size, P), zt, n, 0.0, g, P, K, window180=W)[0], K)
    return fwhm(Z_GRID, np.hypot(M[0], M[1]))


def run(d, n, key, NS, mode, g, **kw):
    """One run; every TR's per-slice [S, D] is saved under d['runs'][key]."""
    if key in d["runs"]:
        return
    t0 = time.perf_counter()
    with np.errstate(divide="ignore", invalid="ignore"):   # neighbours without an echo: D undefined
        r = run_multislice(NS, 0.2, n, mode, g, P, **kw)
    d["runs"][key] = dict(n=n, NS=NS, mode=mode if NS > 1 else "single", gap=0.2, g=g, options=kw,
                          per_tr=[{str(k): [S, D if np.isfinite(D) else None] for k, (S, D) in tr.items()}
                                  for tr in r["per_tr"]],
                          params=dict(P=P, K=K, spoil=True, rephase_frac=0.5), git=git_state(),
                          runtime_s=round(time.perf_counter() - t0, 2))
    save_json(OUT / f"more_n{n}.json", d)
    print(f"  n{n} {key}: {d['runs'][key]['runtime_s']} s", flush=True)


def simulate(n):
    d, info = load(n), choose_g(n)
    g = info["g"]["same_width"]
    if not d["g"]:
        gs = np.round(np.arange(0.40, 0.8001, 0.005), 3)
        ws = np.array([width180(n, x) for x in gs])
        i = int(np.argmin(np.abs(ws * 1e3 - info["echo_mm_none"])))
        d["g"] = dict(both=g, only180=float(gs[i]), echo_mm_target=info["echo_mm_none"],
                      echo_mm_only180=ws[i] * 1e3, echo_mm_only180_gboth=width180(n, g) * 1e3)
    print(f"n = {n}: g = {d['g']}", flush=True)
    run(d, n, "steady/single", 1, "sequential", g, window=W, n_TR=N_TR)
    for m in MODES:
        run(d, n, f"steady/{m}", 13, m, g, window=W, n_TR=N_TR)
    for s, gg in (("only180", d["g"]["only180"]), ("only180_gboth", g)):
        run(d, n, f"{s}/single", 1, "sequential", gg, window180=W)
        for m in MODES:
            run(d, n, f"{s}/{m}", 13, m, gg, window180=W)
    for m in MODES:
        for nm in ("90only", "180only"):
            run(d, n, f"decomp/{m}_{nm}", 13, m, g, window=W, neighbour_mode=nm, target=TARGET[m])


# ---------------------------------------------------------------- analysis
def summ(tr, S0):
    S = np.array([v[0] for v in tr.values()])
    return 100 * S.mean() / S0, 100 * S.std(ddof=1) / S.mean()


def steady(n, mode, w, i):
    """(mean % of S0, CV %) at TR index i; w = 'none' or 'hamming'."""
    if w == "none":
        r, b = (json.loads((EXT_RUNS / f"{ext_key(n, m, 13, 0.2, N_TR, P['T1'])}.json").read_text())
                for m in (mode, None))
    else:
        runs = load(n)["runs"]
        r, b = runs[f"steady/{mode}"], runs["steady/single"]
    return summ(r["per_tr"][i], b["per_tr"][i]["1"][0])


def only180(n, mode, s="only180"):
    runs = load(n)["runs"]
    return summ(runs[f"{s}/{mode}"]["per_tr"][0], runs[f"{s}/single"]["per_tr"][0]["1"][0])


def first(n, mode, s):
    x = stats(get(s, n, mode, 13, 0.2))
    return x["mean"], x["cv"]


def decomp(n, mode):
    """Losses (% of S0) of the target: full, 90 only, 180 only (Hamming, same_width)."""
    k, S0 = str(TARGET[mode]), get("same_width", n)["S0"]
    runs = load(n)["runs"]
    full = 100 * (1 - get("same_width", n, mode, 13, 0.2)["per_slice"][k]["S"] / S0)
    return (full,) + tuple(100 * (1 - runs[f"decomp/{mode}_{x}"]["per_tr"][0][k][0] / S0)
                           for x in ("90only", "180only"))


def plain_decomp():
    return json.loads((ROOT / "results" / "ext" / "decomp" / "summary.json").read_text())


def tables():
    o = ["# Hamming window: steady state, window on the 180 only, decomposition", "",
         "NS = 13, gap 20 %. Mean signal as % of the matching single slice / CV %. "
         "'Hamming' = window on both pulses at the plain sinc's echo width (same_width).", "",
         f"## Steady state (TR {N_TR}; each run has its own single slice at the same TR)", "",
         "| n | order | plain, TR 1 | Hamming, TR 1 | plain, TR 6 | Hamming, TR 6 | Hamming change TR 5 to 6 (pp) |",
         "|---|---|---|---|---|---|---|"]
    f = lambda x: f"{x[0]:.2f} / {x[1]:.2f}"
    for n in PULSES:
        for m in MODES:
            h = steady(n, m, W, -1)
            o.append(f"| {n} | {m} | {f(steady(n, m, 'none', 0))} | {f(steady(n, m, W, 0))} | "
                     f"{f(steady(n, m, 'none', -1))} | {f(h)} | {h[0] - steady(n, m, W, -2)[0]:+.3f} |")
    o += ["", "## Window on the 180 only (first pass)", "",
          "| n | order | plain | Hamming both | Hamming 180 only, same width | Hamming 180 only, g of both |",
          "|---|---|---|---|---|---|"]
    for n in PULSES:
        for m in MODES:
            o.append(f"| {n} | {m} | {f(first(n, m, 'none'))} | {f(first(n, m, 'same_width'))} | "
                     f"{f(only180(n, m))} | {f(only180(n, m, 'only180_gboth'))} |")
    o += ["", "| n | g, both | g, 180 only | echo FWHM target (mm) | 180 only, same width | 180 only, g of both |",
          "|---|---|---|---|---|---|"]
    for n in PULSES:
        g = load(n)["g"]
        o.append(f"| {n} | {g['both']:.3f} | {g['only180']:.3f} | {g['echo_mm_target']:.3f} | "
                 f"{g['echo_mm_only180']:.3f} | {g['echo_mm_only180_gboth']:.3f} |")
    o += ["", "## Decomposition with Hamming on both pulses (first pass)", "",
          "Loss of the target slice, % of S0. 180 share = loss_180 / (loss_90 + loss_180).", "",
          "| n | order (target) | full | 90 only | 180 only | 180 share | interaction |",
          "|---|---|---|---|---|---|---|"]
    for n in PULSES:
        for m in MODES:
            a, b, c = decomp(n, m)
            o.append(f"| {n} | {m} ({TARGET[m]}) | {a:.3f} | {b:.3f} | {c:.3f} | "
                     f"{100 * c / (b + c):.2f} % | {a - b - c:+.3f} |")
    txt = "\n".join(o) + "\n"
    (OUT / "more.md").write_text(txt, encoding="utf-8")
    print(txt)


def figure():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False})
    BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#00a888"
    fig, axs = plt.subplots(2, 2, figsize=(13, 9), sharey="row")
    x = np.arange(3)
    for c, m in enumerate(MODES):
        for r, bars in enumerate((
                (("plain sinc", BLUE, lambda n: steady(n, m, "none", -1)[0]),
                 ("Hamming (both pulses)", ORANGE, lambda n: steady(n, m, W, -1)[0])),
                (("plain sinc", BLUE, lambda n: first(n, m, "none")[0]),
                 ("Hamming on both pulses", ORANGE, lambda n: first(n, m, "same_width")[0]),
                 ("Hamming on the 180 only", AQUA, lambda n: only180(n, m)[0])))):
            ax, w = axs[r, c], 0.8 / len(bars)
            for j, (lab, col, fn) in enumerate(bars):
                v = [100 - fn(n) for n in PULSES]
                xs = x + (j - (len(bars) - 1) / 2) * w
                ax.bar(xs, v, w * 0.92, color=col, label=lab)
                for a, b in zip(xs, v):
                    ax.text(a, b + 0.25, f"{b:.1f}", ha="center", fontsize=9, color="0.3")
            ax.set(xticks=x, xticklabels=[f"±{n}π" for n in PULSES],
                   title=f"{'Steady state (TR 6)' if r == 0 else 'First pass'}, {m}")
            if c == 0:
                ax.set_ylabel("mean signal loss (% of S0)")
                ax.legend(fontsize=9)
    fig.suptitle("Crosstalk loss at equal slice width, NS = 13, gap 20 % (lower is better)")
    fig.tight_layout()
    fig.savefig(FIG / "window_more.png", dpi=150)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, choices=PULSES, help="simulate this pulse only")
    ap.add_argument("--plot", action="store_true", help="tables and figure from saved runs")
    args = ap.parse_args()
    if not args.plot:
        for n in ((args.n,) if args.n else PULSES):
            simulate(n)
    if args.n is None:
        tables()
        figure()
