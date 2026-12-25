"""Extension: digital phantom with three tissues side by side (CSF, gray, white matter).
Part A (runs R1-R3): one simulated column per tissue, b1_scale = 1, +-3pi, NS 13, gap 20 %,
both orders. Every run lasts N_TR = 20 TRs and every TR is saved, so one run gives
  the first pass (TR 1), the proposal's steady-state point (TR 6) and a check of whether
  each tissue has really settled (TR 20; CSF, with T1 = 4.3 s, has not by TR 6).
Each column has its own single-slice baseline S0 (same tissue, B1 and TR number).
Correction (R3): S_corr = S_k / r_k with r_k = S_k / S0 of the gray-matter, B1 = 1 column
at the same order and TR, i.e. one shared model for every tissue.
Part B (run R4): the same three tissues at 9 b1_scale levels, 0.85-1.15 (27 columns), both
orders, corrected with the same gray-matter, B1 = 1 model. CSF runs 20 TRs (40 at the
two lowest B1 levels), gray and white matter 6 (settled by then, see n_tr).
One file per column in results/ext/phantom/runs (resumable; --force recomputes).
Outputs: results/ext/phantom/summary.csv, figures P1-P5, the S0 curve and the residual against B1 in
figures/ext/phantom.
Run: python -m experiments.ext_phantom [--force] [--workers N]"""
import argparse
import csv
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

from src.bloch import P
from src.ext import EXT, ROOT
from src.metrics import summarise
from src.phantom import (B1_LEVELS, NAMES, STRIPES, TISSUES, b1_profile, column, display_image,
                         part_a_columns, part_b_columns)
from src.results_io import MODES
from src.runner import git_state
from src.sequence import K, Z_MULTI, g180_key, g180_settings, load_g_opt, run_multislice

OUT = EXT / "phantom"
RUNS = OUT / "runs"
FIG = ROOT / "figures" / "ext" / "phantom"
N, NS, GAP, N_TR = 3, 13, 0.2, 20
G = load_g_opt(N, P)                    # a property of the pulse, the same for every tissue


def n_tr(col):
    """TRs simulated for a column. CSF needs 20 to settle, and 40 at the two lowest B1
    levels (weaker pulses leave more memory from TR to TR: at B1 = 0.85 its S0 is still
    1.2 % off at TR 20). Gray and white matter have settled by TR 6 (S0 within 0.5 % at
    B1 = 0.85 and 1.15), so their Part B columns stop there."""
    if col["tissue"] == "CSF" and col["b1_scale"] < 0.9:
        return 40
    return N_TR if col["tissue"] == "CSF" or col["b1_scale"] == 1.0 else 6


def col_key(mode, col):
    """e.g. 'n3_interleaved_NS13_gap20_nTR20_CSF_b1_1.0000' ('n3_single_...' = baseline)."""
    head = f"n{N}_single" if mode is None else f"n{N}_{mode}_NS{NS}_gap{round(GAP * 100)}"
    return f"{head}_nTR{n_tr(col)}_{col['tissue']}_b1_{col['b1_scale']:.4f}"


def run_chunk(mode, columns):
    """Simulate a few columns (same tissue and n_TR) in one call; one file per column."""
    n_TR = n_tr(columns[0])
    assert all(n_tr(c) == n_TR for c in columns)
    t0 = time.perf_counter()
    r = run_multislice(1 if mode is None else NS, GAP, N, mode or "sequential", G, P,
                       n_TR=n_TR, columns=columns)
    runtime = time.perf_counter() - t0
    for col, res in zip(columns, r["columns"]):
        key = col_key(mode, col)
        data = dict(key=key, n=N, mode=mode or "single", NS=1 if mode is None else NS, gap=GAP, g=G,
                    g180_key=g180_key(g180_settings(N, P)), n_TR=n_TR, column=col,
                    tissue_source=TISSUES[col["tissue"]],
                    order=[int(k) for k in res["per_tr"][0]],
                    per_tr=[{str(k): [float(S), float(D)] for k, (S, D) in tr.items()} for tr in res["per_tr"]],
                    params=dict(P=dict(P, T1=col["T1"], T2=col["T2"]), K=K, spoil=True, window="none",
                                rephase_frac=0.5, rf="frame", region="nominal",
                                grid=dict(z_min_m=float(Z_MULTI[0]), z_max_m=float(Z_MULTI[-1]),
                                          nz=int(Z_MULTI.size))),
                    git=git_state(), columns_in_call=len(columns), runtime_s=round(runtime, 2),
                    finished=time.strftime("%Y-%m-%d %H:%M:%S"))
        tmp = RUNS / f"{key}.tmp"
        tmp.write_text(json.dumps(data, indent=1))
        tmp.replace(RUNS / f"{key}.json")
    return [col_key(mode, c) for c in columns], runtime


def run_all(columns, workers, force=False):
    """Run every missing (order or baseline, column). A few columns of one tissue share a
    call: 2 for the long CSF runs, 3 otherwise (larger stacks are slower per column)."""
    RUNS.mkdir(parents=True, exist_ok=True)
    jobs = []
    for mode in (*MODES, None):
        todo = [c for c in columns if force or not (RUNS / f"{col_key(mode, c)}.json").exists()]
        groups = {}
        for c in todo:
            groups.setdefault((c["tissue"], n_tr(c)), []).append(c)
        for (_, trs), cs in groups.items():
            size = {40: 1, N_TR: 2}.get(trs, 3)
            jobs += [(mode, cs[i:i + size]) for i in range(0, len(cs), size)]
    jobs.sort(key=lambda j: -(j[0] is not None) * n_tr(j[1][0]) * len(j[1]))     # longest first
    print(f"{len(jobs)} simulations to run", flush=True)
    if jobs:
        with ProcessPoolExecutor(workers) as ex:
            for f in as_completed([ex.submit(run_chunk, *j) for j in jobs]):
                keys, s = f.result()
                print(f"  done ({s:.0f} s)  {', '.join(keys)}", flush=True)


def load(mode, col):
    return json.loads((RUNS / f"{col_key(mode, col)}.json").read_text())


# ---------------------------------------------------------------- analysis
KS = np.arange(1, NS + 1)
ODD = KS % 2 == 1
INNER = (KS > 1) & (KS < NS)            # slices with two neighbours
PASSES = {1: "first pass (TR 1)", 6: "TR 6", 20: "TR 20"}


def signals(mode, col, tr):
    """(S per slice, S0) of one column at TR tr (1-based)."""
    S = load(mode, col)["per_tr"][tr - 1]
    return np.array([S[str(k)][0] for k in KS]), load(None, col)["per_tr"][tr - 1]["1"][0]


def model_factor(mode, tr):
    """r_k = S_k / S0 of the shared correction model: gray matter, b1_scale = 1.
    Simulated for N_TR = 20 TRs and constant long before that, so TR 40 uses TR 20."""
    S, S0 = signals(mode, column("GM"), min(tr, N_TR))
    return S / S0


def cv(x):
    return 100 * x.std(ddof=1) / x.mean()


def analyse(mode, col, tr, part="A"):
    """One summary row (all percentages are of the column's own S0 at the same TR)."""
    S, S0 = signals(mode, col, tr)
    rel, corr = 100 * S / S0, S / model_factor(mode, tr) / S0
    m = summarise({k: (s, 0.0) for k, s in zip(KS, S)}, S0)
    inter = mode == "interleaved"
    last = load(None, col)["per_tr"][-1]["1"][0]
    return dict(part=part, tissue=col["tissue"], T1_ms=1000 * col["T1"], T2_ms=1000 * col["T2"],
                b1_scale=col["b1_scale"], order=mode, TR_number=tr, S0_abs=S0, mean_S_abs=S.mean(),
                S0_vs_last_TR_pct=100 * S0 / last,
                mean_pct=m["mean_pct"], cv_pct=m["cv_pct"],
                odd_pct=m["odd_pct"] if inter else "", even_pct=m["even_pct"] if inter else "",
                odd_minus_even=rel[ODD].mean() - rel[~ODD].mean() if inter else "",
                odd_minus_even_inner=rel[ODD & INNER].mean() - rel[~ODD & INNER].mean() if inter else "",
                range_2_13=np.ptp(rel[1:]),
                residual_cv_pct=cv(corr), bias_pct=100 * np.abs(corr - 1).max(),
                residual_mean_pct=100 * (corr.mean() - 1))


# Part B. "Settled" is TR 6 for gray and white matter and the last TR for CSF (20 or 40).
def pass_tr(col, settled):
    if not settled:
        return 1
    return n_tr(col) if col["tissue"] == "CSF" else 6


def residual(mode, col, settled):
    """S_corr / S0 - 1 (%) per slice, S0 = the column's own (same tissue and B1)."""
    tr = pass_tr(col, settled)
    S, S0 = signals(mode, col, tr)
    return 100 * (S / model_factor(mode, tr) / S0 - 1)


TR_LABEL = {"CSF": "20-40", "GM": "6", "WM": "6"}


def h4_table():
    """How the residual follows B1: per order, pass, tissue and slice group, the Pearson r
    over the 9 B1 levels, whether it changes in one direction only, and its size at the ends."""
    b = np.array(B1_LEVELS)
    groups = {"all slices": KS > 0, "slice 1": KS == 1, "inner odd": ODD & INNER, "even": ~ODD}
    rows = []
    for mode in MODES:
        for settled in (False, True):
            for t in STRIPES:
                R = np.array([residual(mode, column(t, x), settled) for x in b])       # level x slice
                for name, sel in groups.items():
                    y = R[:, sel].mean(axis=1)
                    d = np.diff(y)
                    rows.append(dict(order=mode, TR_number=TR_LABEL[t] if settled else "1", tissue=t, slices=name,
                                     pearson_r=float(np.corrcoef(b, y)[0, 1]),
                                     monotonic=bool(np.all(d < 0) or np.all(d > 0)),
                                     **{f"b1_{x:g}": float(v) for x, v in zip(b, y)}))
    return rows


def write_csv(name, rows):
    with open(OUT / name, "w", newline="") as f:
        w = csv.DictWriter(f, rows[0].keys())
        w.writeheader()
        w.writerows({k: round(v, 4) if isinstance(v, float) else v for k, v in r.items()} for r in rows)


# ---------------------------------------------------------------- figures
INK, INK2, GRID = "#191919", "#666666", "#e7e7e7"
COL = {"CSF": "#257de0", "GM": "#f47230", "WM": "#00b894"}
MARK = {"CSF": "o", "GM": "s", "WM": "^"}
SEQ = LinearSegmentedColormap.from_list("loss", ["#0e3d7e", "#257de0", "#84b9f3", "#f4f9ff"])
DIV = LinearSegmentedColormap.from_list("resid", ["#0f4a96", "#6aabf1", "#efefef", "#f6a178", "#b8430c"])
plt.rcParams.update({"font.size": 10, "axes.edgecolor": "#c2c2c2", "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "text.color": INK,
                     "axes.titlecolor": INK, "axes.titlesize": 11})
W = 20                                  # display columns per stripe


def image_panel(ax, values, cmap, lo, hi):
    img = display_image(values, part_a_columns(), W)
    im = ax.imshow(img, cmap=cmap, vmin=lo, vmax=hi, aspect="auto", interpolation="nearest",
                   extent=(0, 3 * W, NS + 0.5, 0.5))
    for x in (W, 2 * W):
        ax.axvline(x, color="white", lw=2)
    ax.set_xticks([W / 2, 3 * W / 2, 5 * W / 2], [NAMES[t] for t in STRIPES])
    ax.set_yticks(KS)
    ax.tick_params(length=0)
    return im


def image_figure(name, trs, value, cmap, lo, hi, label, title):
    fig, axes = plt.subplots(len(trs), 2, figsize=(9.5, 0.6 + 3.7 * len(trs)), squeeze=False,
                             layout="constrained")
    for row, tr in zip(axes, trs):
        for ax, mode in zip(row, MODES):
            im = image_panel(ax, value(mode, tr), cmap, lo, hi)
            ax.set_title(f"{mode}, {PASSES[tr]}")
        row[0].set_ylabel("slice number")
    fig.colorbar(im, ax=axes, label=label, shrink=0.8)
    fig.suptitle(title, fontsize=12)
    fig.savefig(FIG / name, dpi=160)
    plt.close(fig)


def rel_matrix(mode, tr):
    return np.column_stack([100 * np.divide(*signals(mode, c, tr)) for c in part_a_columns()])


def resid_matrix(mode, tr):
    return rel_matrix(mode, tr) / model_factor(mode, tr)[:, None] - 100


def figure_p5():
    """Residual pseudo-images with the B1 profile above. The B1 ramp spans the whole image,
    so each stripe sees only its own third of it."""
    cols, b1 = part_b_columns(), b1_profile(3 * W)
    x = np.arange(3 * W) + 0.5
    fig, axes = plt.subplots(4, 2, figsize=(9.5, 9.6), layout="constrained",
                             gridspec_kw=dict(height_ratios=[1, 3.6, 1, 3.6]))
    for i, settled in enumerate((False, True)):
        for j, mode in enumerate(MODES):
            top, ax = axes[2 * i, j], axes[2 * i + 1, j]
            top.plot(x, b1, color=INK2, lw=2)
            top.axhline(1, color="#c2c2c2", lw=1)
            top.set(xlim=(0, 3 * W), ylim=(0.8, 1.2), xticks=[], yticks=[0.85, 1, 1.15])
            top.set_title(f"{mode}, {'settled (CSF TR 20-40, others TR 6)' if settled else 'first pass (TR 1)'}")
            top.spines[["top", "right"]].set_visible(False)
            R = np.column_stack([residual(mode, c, settled) for c in cols])
            im = ax.imshow(display_image(R, cols, W, b1), cmap=DIV, vmin=-6, vmax=6, aspect="auto",
                           interpolation="nearest", extent=(0, 3 * W, NS + 0.5, 0.5))
            for e in (W, 2 * W):
                ax.axvline(e, color="white", lw=2)
            ax.set_xticks([W / 2, 3 * W / 2, 5 * W / 2], [NAMES[t] for t in STRIPES])
            ax.set_yticks(KS)
            ax.tick_params(length=0)
        axes[2 * i, 0].set_ylabel("B1 scale")
        axes[2 * i + 1, 0].set_ylabel("slice number")
    fig.colorbar(im, ax=axes, label="S_corr / S0 - 1 (%)", shrink=0.6)
    fig.suptitle("P5. Error left after correction when B1 varies across the image", fontsize=12)
    fig.savefig(FIG / "P5_b1_residual.png", dpi=160)
    plt.close(fig)

    fig, axes = plt.subplots(2, 2, figsize=(10, 7.4), sharex=True, sharey=True, layout="constrained")
    for i, settled in enumerate((False, True)):
        for ax, mode in zip(axes[i], MODES):
            for t in STRIPES:
                R = np.array([residual(mode, column(t, b), settled) for b in B1_LEVELS])
                ax.plot(B1_LEVELS, R[:, 5], marker=MARK[t], ms=6, lw=2, mec="white", mew=0.8,
                        color=COL[t], label=f"{NAMES[t]}, slice 6")
                ax.plot(B1_LEVELS, R[:, 6], lw=1.6, ls="--", color=COL[t], label=f"{NAMES[t]}, slice 7")
            ax.axhline(0, color=INK2, lw=1)
            ax.set_title(f"{mode}, {'settled (CSF TR 20-40, others TR 6)' if settled else 'first pass (TR 1)'}")
            style(ax)
        axes[i, 0].set_ylabel("error after correction (%)")
    for ax in axes[1]:
        ax.set_xlabel("B1 scale (1 = what the model assumes)")
    axes[0, 0].legend(frameon=False, fontsize=8, ncols=2)
    fig.suptitle("Error after correction against B1, slices 6 and 7", fontsize=12)
    fig.savefig(FIG / "P5b_residual_vs_b1.png", dpi=160)
    plt.close(fig)


def style(ax):
    ax.grid(color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)


def figures():
    FIG.mkdir(parents=True, exist_ok=True)
    sig = "signal, % of the tissue's own single-slice S0"
    image_figure("P1_first_pass.png", (1,), rel_matrix, SEQ, 90, 100, sig, "P1. Pseudo-images, first pass")
    image_figure("P2_steady_state.png", (6, 20), rel_matrix, SEQ, 90, 100, sig,
                 "P2. Pseudo-images after repeated TRs (CSF has settled only at TR 20)")
    image_figure("P4_residual.png", (1, 6, 20), resid_matrix, DIV, -2, 2,
                 "S_corr / S0 - 1 (%)", "P4. Error left after correcting every tissue with the gray-matter model")

    fig, axes = plt.subplots(3, 2, figsize=(10, 9.5), sharex=True, sharey=True, layout="constrained")
    for row, tr in zip(axes, PASSES):
        for ax, mode in zip(row, MODES):
            for t in STRIPES:
                ax.plot(KS, 100 * np.divide(*signals(mode, column(t), tr)), marker=MARK[t], ms=6, lw=2,
                        mec="white", mew=0.8, color=COL[t], label=NAMES[t])
            ax.set_title(f"{mode}, {PASSES[tr]}")
            ax.set_xticks(KS)
            style(ax)
        row[0].set_ylabel("signal (% of own S0)")
    for ax in axes[-1]:
        ax.set_xlabel("slice number")
    axes[0, 1].legend(frameon=False)
    fig.suptitle("P3. Signal of each slice, by tissue", fontsize=12)
    fig.savefig(FIG / "P3_per_slice.png", dpi=160)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7.5, 4.2), layout="constrained")
    trs = np.arange(1, N_TR + 1)
    for t in STRIPES:
        y = [r["1"][0] for r in load(None, column(t))["per_tr"]]
        ax.plot(trs, y, marker=MARK[t], ms=6, lw=2, mec="white", mew=0.8, color=COL[t], label=NAMES[t])
    ax.axvline(6, color=INK2, lw=1, ls=":")
    ax.text(6.2, 76, "TR 6", color=INK2)
    ax.set(xlabel="TR number", ylabel="single-slice signal S0 (absolute units)", ylim=(0, 90))
    ax.set_xticks(trs)
    ax.set_title("S0 of each tissue settling over repeated TRs")
    ax.legend(frameon=False)
    style(ax)
    fig.savefig(FIG / "S0_settling.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    ap = argparse.ArgumentParser()
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()
    t0 = time.perf_counter()
    run_all(part_a_columns() + [c for c in part_b_columns() if c["b1_scale"] != 1.0], args.workers, args.force)
    print(f"runtime this call: {time.perf_counter() - t0:.0f} s")
    rows = [analyse(m, c, tr) for tr in PASSES for m in MODES for c in part_a_columns()]
    rows += [analyse(m, c, pass_tr(c, ss), "B")
             for ss in (False, True) for m in MODES for c in part_b_columns()]
    write_csv("summary.csv", rows)
    h4 = h4_table()
    write_csv("h4_residual_vs_b1.csv", h4)
    figures()
    figure_p5()
    f = lambda v: f"{v:8.3f}" if v != "" else f"{'':>8}"
    cols = ("S0_abs", "mean_S_abs", "S0_vs_last_TR_pct", "mean_pct", "cv_pct", "odd_minus_even",
            "odd_minus_even_inner", "range_2_13", "residual_cv_pct", "bias_pct", "residual_mean_pct")
    print("part TR order tissue b1 | " + " | ".join(cols))
    for r in rows:
        print(f"{r['part']} {r['TR_number']:2d} {r['order'][:3]} {r['tissue']:>3} {r['b1_scale']:.4f} " + " ".join(f(r[c]) for c in cols))
    print("H4: residual (%) at each B1 level")
    for r in h4:
        print(f"{r['order'][:3]} TR{r['TR_number']:<5} {r['tissue']:>3} {r['slices']:<10} r={r['pearson_r']:+.3f}"
              f" {'mono' if r['monotonic'] else 'NOT mono':8} "
              + " ".join(f"{r[f'b1_{x:g}']:+6.2f}" for x in B1_LEVELS))
