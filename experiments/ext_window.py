"""Extension: Hamming-windowed sinc vs the paper's plain (truncated) sinc.
The plain sinc runs are the saved core sweep (results/core); only Hamming is simulated here.
The Hamming 180 needs its own gradient scale g, and the result depends on how g is chosen,
so three sets are run:
  rule        g from the project's rule (echo FWHM >= 0.95 f90), redone for the Hamming pulse
  same_g      the plain sinc's g_opt, so only the pulse shape changes
  same_width  g (step 0.005) that gives the same echo FWHM as the plain sinc at its g_opt
Each set has its own single-slice baseline S0. 'rule' covers the paper's Tables 1-4 (33 runs);
the other two cover NS = 13 only (15 runs each). A scan of g at NS = 3 (both windows) then
gives the loss as a function of the echo width, which does not depend on any rule.
First pass (n_TR = 1), spoiler on, K = 4. Finished runs are skipped (resumable).
Results: results/ext/window/, figures: figures/ext/window_*.png
Run from the project root:
  .venv/Scripts/python.exe -m experiments.ext_window            # simulate, then table and figures
  .venv/Scripts/python.exe -m experiments.ext_window --n 3      # simulate one pulse only
  .venv/Scripts/python.exe -m experiments.ext_window --plot     # table and figures only"""
import argparse
import json
import sys
import time

import numpy as np

from src.bloch import GAMMA, P, apply_rf
from src.metrics import fwhm, slice_metrics
from src.pulses import WINDOWS, g90, sinc_pulse
from src.results_io import (CORE, MODES, NS_LIST, PULSES, ROOT, load_paper, load_profiles,
                            per_slice_arrays, run_key)
from src.runner import git_state
from src.sequence import (K, Z_GRID, equilibrium, excite, load_g_opt, optimise_g180,
                          run_multislice, spin_echo, tile_grid, voxel_avg)

OUT = ROOT / "results" / "ext" / "window"
FIG = ROOT / "figures" / "ext"
W = "hamming"
SETS = ("rule", "same_g", "same_width")
SCAN_G = (0.35, 0.45, 0.55, 0.65, 0.75, 0.85)


def save_json(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=1))
    tmp.replace(path)


def echo_single(n, g, window):
    """Voxel-averaged echo of a single slice at z = 0 on Z_GRID."""
    zt = tile_grid(Z_GRID, K)
    return voxel_avg(spin_echo(equilibrium(zt.size, P), zt, n, 0.0, g, P, K, window=window)[0], K)


def width(n, g, window):
    Me = echo_single(n, g, window)
    return fwhm(Z_GRID, np.hypot(Me[0], Me[1]))


def choose_g(n):
    """g of each set for sinc order n, with the widths behind the choice (cached per n)."""
    path = OUT / f"g_n{n}.json"
    if path.exists():
        return json.loads(path.read_text())
    g_none = load_g_opt(n, P)
    g_rule, _, _, f90 = optimise_g180(n, P, window=W)
    target = width(n, g_none, "none")
    gs = np.round(np.arange(0.40, 0.7501, 0.005), 3)
    ws = np.array([width(n, g, W) for g in gs])
    g_width = float(gs[np.argmin(np.abs(ws - target))])
    g = dict(rule=g_rule, same_g=g_none, same_width=g_width)
    d = dict(n=n, g=g, g_none=g_none, f90_mm=f90 * 1e3, echo_mm_none=target * 1e3,
             echo_mm={s: width(n, g[s], W) * 1e3 for s in SETS})
    save_json(path, d)
    return d


def load_runs(n):
    """All saved runs of sinc order n: {'<set>/<key>': run dict}, kept in one file."""
    path = OUT / f"runs_n{n}.json"
    return json.loads(path.read_text()) if path.exists() else {}


def do_run(runs, key, n, mode, NS, gap, g, window, S0=None, D0=None):
    """One run in the core format, added to runs and saved; mode None = single-slice baseline.
    The profiles needed for the figure (same_width, single and sequential NS 13) are saved too."""
    if key in runs:
        return runs[key]
    t0 = time.perf_counter()
    r = run_multislice(1 if mode is None else NS, gap or 0.2, n, mode or "sequential", g, P,
                       window=window)
    res = r["per_tr"][0]
    if mode is None:
        S0, D0 = res[1]
    data = dict(key=key, n=n, mode=mode or "single", NS=1 if mode is None else NS, gap=gap,
                g=g, S0=S0, D0=D0,
                per_slice={str(k): dict(S=S, D=D, S_pct=100 * S / S0) for k, (S, D) in res.items()},
                params=dict(P=P, K=K, n_TR=1, spoil=True, window=window, rephase_frac=0.5),
                git=git_state(), runtime_s=round(time.perf_counter() - t0, 2))
    if key in (f"same_width/{run_key(n)}", f"same_width/{run_key(n, 'sequential', 13, 0.2)}"):
        p = OUT / "profiles" / f"{key.replace('/', '_')}.npz"
        p.parent.mkdir(parents=True, exist_ok=True)
        ks = sorted(r["profiles"])
        np.savez_compressed(p, z=r["z"], ks=np.array(ks),
                            centres=np.array([r["centres"][k] for k in ks]),
                            profiles=np.array([r["profiles"][k] for k in ks]))
    runs[key] = data
    save_json(OUT / f"runs_n{n}.json", runs)
    print(f"  {key}: {data['runtime_s']} s", flush=True)
    return data


def simulate(n):
    info, runs = choose_g(n), load_runs(n)
    print(f"n = {n}: plain g {info['g_none']}, Hamming g {info['g']}", flush=True)
    for s in SETS:
        g = info["g"][s]
        b = do_run(runs, f"{s}/{run_key(n)}", n, None, 1, None, g, W)
        cfg = [(m, NS, 0.2) for NS in (NS_LIST if s == "rule" else (13,)) for m in MODES]
        cfg += [(m, 13, 1.0) for m in MODES]
        for m, NS, gap in cfg:
            do_run(runs, f"{s}/{run_key(n, m, NS, gap)}", n, m, NS, gap, g, W, b["S0"], b["D0"])
    for w in WINDOWS:
        for g in SCAN_G:
            tag = f"scan/n{n}_{w}_g{g:.2f}"
            b = do_run(runs, f"{tag}_single", n, None, 1, None, g, w)
            do_run(runs, f"{tag}_seq3", n, "sequential", 3, 0.2, g, w, b["S0"], b["D0"])


# ---------------------------------------------------------------- analysis
def stats(run):
    _, S, D = per_slice_arrays(run)
    return dict(mean=100 * S.mean() / run["S0"], cv=100 * S.std(ddof=1) / S.mean(),
                S=S, S0=run["S0"], D0=run["D0"], DD0=D.mean() / run["D0"])


def get(s, n, mode=None, NS=None, gap=None):
    key = run_key(n, mode, NS, gap)
    if s == "none":
        return json.loads((CORE / "runs" / f"{key}.json").read_text())
    return load_runs(n)[f"{s}/{key}"]


def paper(n, mode, NS, gap):
    p = load_paper()
    m, sd = (p["table1_signal_gap20"][str(n)][mode][str(NS)] if gap == 0.2
             else p["table3_signal_NS13"][str(n)][mode]["100"])
    return 100 * m / p["S0"][str(n)], 100 * sd / m


def pulse_facts(n, window, g):
    """Peak B1 (uT) of the 90, relative 90 energy, worst 90 sidelobe beyond 4 mm, and the mean
    Mz the 180 takes from the neighbour slice (centre 6 mm away) when played from equilibrium."""
    t, a = sinc_pulse(n, P['tau'], P['dt'], window)
    gB1 = np.pi / 2 / (a.sum() * P['dt'])
    M = excite(equilibrium(Z_GRID.size, P), Z_GRID, n, 0.0, P, window=window)
    Mz = apply_rf(equilibrium(Z_GRID.size, P), Z_GRID, (t, a), 180, 0, g * g90(P), 0.0, P)[2]
    nb = np.abs(Z_GRID - 6e-3) <= P['thk'] / 2 + 1e-12
    return dict(B1=gB1 / GAMMA * 1e6, energy=gB1 ** 2 * np.sum(a ** 2) * P['dt'],
                side=np.hypot(M[0], M[1])[np.abs(Z_GRID) > 4e-3].max(), hit=1 - Mz[nb].mean())


def tables():
    out = []
    info = {n: choose_g(n) for n in PULSES}
    out += ["# Hamming-windowed sinc vs plain sinc", "",
            "First pass, spoiler on, K = 4. Signal as % of each pulse's own single-slice S0; "
            "CV = SD/mean over the slices. 'plain' = results/core.", "",
            "## Pulses and gradients", "",
            "S0 is relative to the plain sinc of the same n. 'hit' = mean Mz the 180 takes from the "
            "next slice (gap 20 %). 90 sidelobe = largest |Mxy| beyond 4 mm.", "",
            "| n | pulse | g | f90 (mm) | echo FWHM (mm) | S0 rel. | D0 (deg) | peak B1, 90 (uT) | 90 sidelobe | hit |",
            "|---|---|---|---|---|---|---|---|---|---|"]
    for n in PULSES:
        i = info[n]
        S_ref = get("none", n)["S0"]
        M = excite(equilibrium(Z_GRID.size, P), Z_GRID, n, 0.0, P)
        f0 = fwhm(Z_GRID, np.hypot(M[0], M[1])) * 1e3
        for s in ("none",) + SETS:
            g = i["g_none"] if s == "none" else i["g"][s]
            f = pulse_facts(n, "none" if s == "none" else W, g)
            b = get(s, n)
            out.append(f"| {n} | {'plain' if s == 'none' else 'Hamming, ' + s} | {g:.3f} | "
                       f"{f0 if s == 'none' else i['f90_mm']:.2f} | "
                       f"{i['echo_mm_none'] if s == 'none' else i['echo_mm'][s]:.2f} | "
                       f"{b['S0'] / S_ref:.3f} | {b['D0']:.2f} | {f['B1']:.2f} | {f['side']:.3f} | {f['hit']:.3f} |")
    out += ["", "## NS = 13", "",
            "Mean % of S0 / CV %.", "",
            "| n | order | gap | plain | Hamming rule | Hamming same_g | Hamming same_width | paper |",
            "|---|---|---|---|---|---|---|---|"]
    for n in PULSES:
        for gap in (0.2, 1.0):
            for m in MODES:
                c = [stats(get(s, n, m, 13, gap)) for s in ("none",) + SETS]
                pm, pcv = paper(n, m, 13, gap)
                out.append(f"| {n} | {m} | {gap:.0%} | " + " | ".join(
                    f"{x['mean']:.2f} / {x['cv']:.2f}" for x in c) + f" | {pm:.2f} / {pcv:.2f} |")
    out += ["", "## All NS, gap 20 %, rule set", "",
            "| n | order | NS | mean % plain | Hamming | paper | CV % plain | Hamming | paper | D/D0 plain | Hamming |",
            "|---|---|---|---|---|---|---|---|---|---|---|"]
    for n in PULSES:
        for m in MODES:
            for NS in NS_LIST:
                a, b = stats(get("none", n, m, NS, 0.2)), stats(get("rule", n, m, NS, 0.2))
                pm, pcv = paper(n, m, NS, 0.2)
                flag = " †" if (n, m, NS) == (4, "sequential", 5) else ""
                out.append(f"| {n} | {m} | {NS} | {a['mean']:.2f} | {b['mean']:.2f} | {pm:.2f}{flag} | "
                           f"{a['cv']:.2f} | {b['cv']:.2f} | {pcv:.2f}{flag} | {a['DD0']:.3f} | {b['DD0']:.3f} |")
    out += ["", "† paper cell excluded, likely a copy error (see results/core/tables.md).", "",
            "## Scan of g, NS = 3 sequential, gap 20 %: mean loss of slices 2-3 vs echo width", "",
            "| n | g | echo FWHM plain (mm) | loss % | echo FWHM Hamming (mm) | loss % |",
            "|---|---|---|---|---|---|"]
    sc = scan_data()
    for n in PULSES:
        for j, g in enumerate(SCAN_G):
            (wa, la), (wb, lb) = sc[n, "none"][:, j], sc[n, W][:, j]
            out.append(f"| {n} | {g:.2f} | {wa:.2f} | {la:.2f} | {wb:.2f} | {lb:.2f} |")
    txt = "\n".join(out) + "\n"
    (OUT / "tables.md").write_text(txt, encoding="utf-8")
    print(txt)


def scan_data():
    """{(n, window): 2 x len(SCAN_G) array of echo FWHM (mm) and mean loss of slices 2-3 (%)}."""
    path = OUT / "scan_summary.json"
    if path.exists():
        d = json.loads(path.read_text())
        return {(int(k[1]), k[3:]): np.array(v) for k, v in d.items()}
    d = {}
    for n in PULSES:
        for w in WINDOWS:
            ws, ls = [], []
            for g in SCAN_G:
                r = load_runs(n)[f"scan/n{n}_{w}_g{g:.2f}_seq3"]
                ws.append(width(n, g, w) * 1e3)
                ls.append(100 - (r["per_slice"]["2"]["S_pct"] + r["per_slice"]["3"]["S_pct"]) / 2)
            d[f"n{n}_{w}"] = [ws, ls]
    save_json(path, d)
    return {(int(k[1]), k[3:]): np.array(v) for k, v in d.items()}


def figures():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False,
                         "axes.grid": True, "grid.color": "0.92", "axes.axisbelow": True})
    BLUE, ORANGE, GREY = "#2a78d6", "#eb6834", "#52514e"
    info = {n: choose_g(n) for n in PULSES}
    h, zm = P['thk'] / 2 * 1e3, Z_GRID * 1e3

    # 1. pulses, 90 profiles (log), Mz after the 180 (same_width g)
    fig, axs = plt.subplots(3, 3, figsize=(13, 9.5), sharey="row")
    for c, n in enumerate(PULSES):
        for w, g, col, lab in (("none", info[n]["g_none"], BLUE, "plain sinc"),
                               (W, info[n]["g"]["same_width"], ORANGE, "Hamming")):
            t, a = sinc_pulse(n, P['tau'], P['dt'], w)
            axs[0, c].plot(t * 1e3, a, c=col, lw=2, label=lab)
            M = excite(equilibrium(Z_GRID.size, P), Z_GRID, n, 0.0, P, window=w)
            axs[1, c].semilogy(zm, np.maximum(np.hypot(M[0], M[1]), 1e-6), c=col, lw=1.6)
            Mz = apply_rf(equilibrium(Z_GRID.size, P), Z_GRID, (t, a), 180, 0, g * g90(P), 0.0, P)[2]
            axs[2, c].plot(zm, Mz, c=col, lw=2, label=f"{lab}, g = {g:.3f}")
        axs[0, c].set(title=f"±{n}π", xlabel="t (ms)")
        axs[1, c].axvspan(-h, h, color="0.93")
        axs[1, c].set(xlim=(-15, 15), ylim=(1e-4, 1.5), xlabel="z (mm)")
        for zc in (-6, 6):
            axs[2, c].axvspan(zc - h, zc + h, color="0.93")
        axs[2, c].set(xlim=(-12, 12), xlabel="z (mm)")
        axs[2, c].legend(fontsize=8, loc="lower right", framealpha=1)
    axs[0, 0].legend(fontsize=9)
    axs[0, 0].set_ylabel("RF envelope a(t)")
    axs[1, 0].set_ylabel("|Mxy| after the 90 (log)\ngrey: the slice")
    axs[2, 0].set_ylabel("Mz after the 180, equal echo width\ngrey: neighbouring slices")
    fig.tight_layout()
    fig.savefig(FIG / "window_pulses.png", dpi=150)

    # 2. loss vs echo width: independent of the rule for g
    sc = scan_data()
    fig, axs = plt.subplots(1, 3, figsize=(13, 4.4), sharey=True)
    for ax, n in zip(axs, PULSES):
        for w, col, lab in (("none", BLUE, "plain sinc"), (W, ORANGE, "Hamming")):
            ws, ls = sc[n, w]
            ax.plot(ws, ls, "o-", c=col, lw=2, ms=6, mec="white", label=lab)
        ax.set(title=f"±{n}π", xlabel="echo slice width, FWHM (mm)")
    axs[0].set(ylabel="mean loss of slices 2–3 (% of S0)", yscale="log")
    axs[0].legend()
    fig.suptitle("Crosstalk vs slice width (each point = one 180° gradient g; NS = 3, sequential, gap 20 %)")
    fig.tight_layout()
    fig.savefig(FIG / "window_tradeoff.png", dpi=150)

    # 3. NS = 13 means
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.8), sharey=True)
    bars = (("none", "plain sinc (core)", BLUE), ("rule", "Hamming, 95 % rule", "#f7c4ad"),
            ("same_width", "Hamming, same width", ORANGE), ("same_g", "Hamming, same g", "#a3401a"))
    for ax, m in zip(axs, MODES):
        for j, (s, lab, col) in enumerate(bars):
            v = [100 - stats(get(s, n, m, 13, 0.2))["mean"] for n in PULSES]
            x = np.arange(3) + (j - 1.5) * 0.2
            ax.bar(x, v, 0.18, color=col, label=lab)
            for xi, vi in zip(x, v):
                ax.text(xi, vi + 0.3, f"{vi:.1f}", ha="center", fontsize=8, color=GREY)
        ax.plot(np.arange(3), [100 - paper(n, m, 13, 0.2)[0] for n in PULSES], "D", c="k", ms=6,
                mfc="white", label="paper (plain sinc)", ls="none", zorder=5)
        ax.set(title=m, xticks=range(3), xticklabels=[f"±{n}π" for n in PULSES])
        ax.grid(axis="x", visible=False)
    axs[0].set_ylabel("mean signal loss (% of S0)")
    axs[1].legend(fontsize=9)
    fig.suptitle("Crosstalk loss, NS = 13, gap 20 % (lower is better)")
    fig.tight_layout()
    fig.savefig(FIG / "window_loss.png", dpi=150)

    # 4. sequential slice 7: single-slice shape vs multislice
    fig, axs = plt.subplots(2, 3, figsize=(13, 7), sharex=True, sharey=True)
    for c, n in enumerate(PULSES):
        for r, (s, col, lab) in enumerate((("none", BLUE, "plain sinc"),
                                           ("same_width", ORANGE, "Hamming, same width"))):
            if s == "none":
                b, q = load_profiles(run_key(n)), load_profiles(run_key(n, "sequential", 13, 0.2))
            else:
                b, q = (dict(np.load(OUT / "profiles" / f"{s}_{k}.npz"))
                        for k in (run_key(n), run_key(n, "sequential", 13, 0.2)))
            i = list(q["ks"]).index(7)
            ax = axs[r, c]
            ax.axvspan(-h, h, color="0.93")
            ax.plot(b["z"] * 1e3, b["profiles"][0], c="0.45", lw=1.5, ls="--", label="single slice")
            ax.plot((q["z"] - q["centres"][i]) * 1e3, q["profiles"][i], c=col, lw=2, label="slice 7 of 13")
            ax.set(xlim=(-6, 6), title=f"±{n}π, {lab}")
            ax.legend(fontsize=8, loc="lower center")
            if r:
                ax.set_xlabel("z − z7 (mm)")
        axs[0, 0].set_ylabel("echo |Mxy|")
        axs[1, 0].set_ylabel("echo |Mxy|")
    fig.tight_layout()
    fig.savefig(FIG / "window_profiles.png", dpi=150)
    print(f"saved figures in {FIG}")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, choices=PULSES, help="simulate this pulse only")
    ap.add_argument("--plot", action="store_true", help="table and figures from saved runs")
    args = ap.parse_args()
    if not args.plot:
        for n in ((args.n,) if args.n else PULSES):
            simulate(n)
    if args.n is None:
        FIG.mkdir(parents=True, exist_ok=True)
        tables()
        figures()
