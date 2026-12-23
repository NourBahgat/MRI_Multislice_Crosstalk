"""Compare the core sweep with the paper's Tables 1-4. Reads results only, never simulates.
Writes results/core/tables.md and figures/core/*.png.
Run from the project root: .venv/Scripts/python.exe -m experiments.core_tables"""
import json
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from src.bloch import P
from src.metrics import improvement
from src.results_io import (CORE, ROOT, MODES, NS_LIST, PULSES, load_all_runs, load_paper,
                            load_profiles, per_slice_arrays, run_key)

sys.stdout.reconfigure(encoding="utf-8")   # tables use symbols like Δ and ±
runs, paper = load_all_runs(), load_paper()
FIG = ROOT / "figures" / "core"
FIG.mkdir(parents=True, exist_ok=True)
EXCL = {("4", "sequential", "5")}         # paper cell identical to its interleaved neighbour
out = []


def emit(line=""):
    out.append(line)
    print(line)


# ---------------------------------------------------------------- statistics
def ours(n, mode, NS, gap=0.2):
    """Normalised statistics of one of our runs."""
    r = runs[run_key(n, mode, NS, gap)]
    ks, S, D = per_slice_arrays(r)
    sd = S.std(ddof=1)
    return dict(mean=100 * S.mean() / r["S0"], sd=100 * sd / r["S0"], cv=100 * sd / S.mean(),
                D=D.mean(), Dsd=D.std(ddof=1), DD0=D.mean() / r["D0"], ks=ks, S=S, D_arr=D,
                S0=r["S0"], D0=r["D0"])


def theirs(n, mode, NS, gap=0.2):
    """Normalised statistics from the paper's absolute [mean, SD] values."""
    n, NS = str(n), str(NS)
    S0, D0 = paper["S0"][n], paper["D0"][n]
    if gap == 0.2:
        m, sd = paper["table1_signal_gap20"][n][mode][NS]
        dm, dsd = paper["table2_dispersion_gap20"][n][mode][NS]
    else:
        m, sd = paper["table3_signal_NS13"][n][mode]["100"]
        dm, dsd = paper["table4_dispersion_NS13"][n][mode]["100"]
    return dict(mean=100 * m / S0, sd=100 * sd / S0, cv=100 * sd / m, D=dm, Dsd=dsd,
                DD0=dm / D0, excluded=(n, mode, NS) in EXCL and gap == 0.2)


def mark(t):
    return " †" if t["excluded"] else ""


# ---------------------------------------------------------------- Tables 1 and 3
emit("# Core sweep vs paper\n")
emit("First pass, spoiler on, K = 4, g = g_opt. Signal as % of each pulse's own "
     "single-slice S0; SD as % of S0; CV = SD/mean. Δ = ours − paper. "
     "† = paper cell excluded (n = 4 sequential NS = 5 duplicates the interleaved cell).\n")
emit("## Signal (Tables 1 and 3)\n")
emit("| n | order | NS | gap | mean % ours | paper | Δ | SD % ours | paper | CV % ours | paper | Δ CV |")
emit("|---|---|---|---|---|---|---|---|---|---|---|---|")
rows = [(n, m, NS, 0.2) for n in PULSES for m in MODES for NS in NS_LIST] + \
       [(n, m, 13, 1.0) for n in PULSES for m in MODES]
for n, mode, NS, gap in rows:
    o, t = ours(n, mode, NS, gap), theirs(n, mode, NS, gap)
    emit(f"| {n} | {mode} | {NS} | {gap:.0%} | {o['mean']:.2f} | {t['mean']:.2f}{mark(t)} | "
         f"{o['mean'] - t['mean']:+.2f} | {o['sd']:.2f} | {t['sd']:.2f} | {o['cv']:.2f} | "
         f"{t['cv']:.2f} | {o['cv'] - t['cv']:+.2f} |")

# ---------------------------------------------------------------- Tables 2 and 4
emit("\n## Phase dispersion (Tables 2 and 4)\n")
emit("D = mean over slices of the per-slice dispersion (degrees), SD across slices, "
     "D/D0 relative to each pulse's own single-slice D0.\n")
emit("| n | order | NS | gap | D ours | SD | D paper | SD | D/D0 ours | paper | Δ |")
emit("|---|---|---|---|---|---|---|---|---|---|---|")
for n, mode, NS, gap in rows:
    o, t = ours(n, mode, NS, gap), theirs(n, mode, NS, gap)
    emit(f"| {n} | {mode} | {NS} | {gap:.0%} | {o['D']:.2f} | {o['Dsd']:.2f} | {t['D']:.2f}{mark(t)} | "
         f"{t['Dsd']:.2f} | {o['DD0']:.3f} | {t['DD0']:.3f} | {o['DD0'] - t['DD0']:+.3f} |")

# ---------------------------------------------------------------- paper-fit g set (NS 13)
FIT_RUNS = ROOT / "results" / "core_fit" / "runs"
fit_runs = {p.stem: json.loads(p.read_text()) for p in sorted(FIT_RUNS.glob("*.json"))}
if fit_runs:
    rule = json.loads((ROOT / "results" / "g180.json").read_text())["paper_fit_rule"]
    emit("\n## NS = 13: default g vs paper-fit g\n")
    emit(f"Paper-fit rule: frac = {rule['frac']:.2f} (largest g with echo FWHM ≥ frac × f90, "
         f"refined to 0.005), g = " + ", ".join(f"n{n} {rule['g'][str(n)]:.3f}" for n in PULSES) +
         ". Default: frac = 0.95, g = " + ", ".join(f"n{n} {runs[run_key(n)]['g']:.3f}" for n in PULSES) + ".\n")
    emit("| n | order | gap | mean % default | paper-fit | paper | CV % default | paper-fit | paper | "
         "D/D0 default | paper-fit | paper |")
    emit("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for n in PULSES:
        for gap in (0.2, 1.0):
            for mode in MODES:
                o, t = ours(n, mode, 13, gap), theirs(n, mode, 13, gap)
                r = fit_runs[run_key(n, mode, 13, gap)]
                _, S, D = per_slice_arrays(r)
                fm, fcv, fdd = 100 * S.mean() / r["S0"], 100 * S.std(ddof=1) / S.mean(), D.mean() / r["D0"]
                emit(f"| {n} | {mode} | {gap:.0%} | {o['mean']:.2f} | {fm:.2f} | {t['mean']:.2f} | "
                     f"{o['cv']:.2f} | {fcv:.2f} | {t['cv']:.2f} | {o['DD0']:.3f} | {fdd:.3f} | {t['DD0']:.3f} |")

# ---------------------------------------------------------------- summary (guide Table 10.2)
emit("\n## Summary, NS = 13, gap 20 %\n")
emit("| n | order | S0/S0(n=3) ours | paper | mean % ours | paper | CV % ours | paper | "
     "D0 ours | paper | D/D0 ours | paper |")
emit("|---|---|---|---|---|---|---|---|---|---|---|---|")
for n in PULSES:
    for mode in MODES:
        o, t = ours(n, mode, 13), theirs(n, mode, 13)
        r_o = o["S0"] / ours(3, mode, 13)["S0"]
        r_p = paper["S0"][str(n)] / paper["S0"]["3"]
        emit(f"| {n} | {mode} | {r_o:.4f} | {r_p:.4f} | {o['mean']:.2f} | {t['mean']:.2f} | "
             f"{o['cv']:.2f} | {t['cv']:.2f} | {o['D0']:.2f} | {paper['D0'][str(n)]:.2f} | "
             f"{o['DD0']:.3f} | {t['DD0']:.3f} |")

# ---------------------------------------------------------------- improvements (guide 9.6)
emit("\n## Improvement of ±3π over ±2π and ±4π (sequential, NS = 13, gap 20 %)\n")
emit("Signal: 100 × (mean/S0 of ±3π − mean/S0 of the other). Dispersion (lower is better): "
     "100 × (D/D0 of the other − D/D0 of ±3π). Both in percentage points.\n")
emit("| quantity | vs | ours | paper reported | formula on paper's numbers |")
emit("|---|---|---|---|---|")
rep = paper["reported_improvements_pi3_seq_NS13"]
best_o, best_t = ours(3, "sequential", 13), theirs(3, "sequential", 13)
for other in (2, 4):
    o, t = ours(other, "sequential", 13), theirs(other, "sequential", 13)
    emit(f"| signal | ±{other}π | {improvement(best_o['mean'] / 100, o['mean'] / 100):.2f} | "
         f"{rep[f'signal_vs_pi{other}']:.2f} | {improvement(best_t['mean'] / 100, t['mean'] / 100):.2f} |")
    emit(f"| dispersion | ±{other}π | {improvement(o['DD0'], best_o['DD0']):.2f} | "
         f"{rep[f'dispersion_vs_pi{other}']:.2f} | {improvement(t['DD0'], best_t['DD0']):.2f} |")

# ---------------------------------------------------------------- checks
emit("\n## Checks: do the paper's qualitative claims hold in our data?\n")
checks = []


def check(name, ok, detail):
    checks.append(ok)
    emit(f"- **{'PASS' if ok else 'FAIL'}**: {name}. {detail}")


pairs = [(n, NS) for n in PULSES for NS in NS_LIST]
diff = {p: ours(*p[:1], "interleaved", p[1])["mean"] - ours(p[0], "sequential", p[1])["mean"] for p in pairs}
bad = [f"n={n} NS={NS} ({d:+.2f})" for (n, NS), d in diff.items() if d <= 0]
check("interleaved mean > sequential mean for every n and NS", not bad,
      f"int − seq: min {min(diff.values()):+.2f}, max {max(diff.values()):+.2f} pp"
      + (f"; fails: {', '.join(bad)}" if bad else ""))

sdr = {p: ours(p[0], "interleaved", p[1])["sd"] / ours(p[0], "sequential", p[1])["sd"] for p in pairs}
bad = [f"n={n} NS={NS}" for (n, NS), v in sdr.items() if v <= 1]
check("interleaved SD > sequential SD for every n and NS", not bad,
      f"SD ratio int/seq: {min(sdr.values()):.2f}..{max(sdr.values()):.2f}"
      + (f"; fails: {', '.join(bad)}" if bad else ""))

det = []
ok3 = True
for mode in MODES:
    for NS in NS_LIST:
        means = {n: ours(n, mode, NS)["mean"] for n in PULSES}
        best = max(means, key=means.get)
        ok3 &= best == 3
        if NS == 13:
            det.append(f"{mode} NS13: " + ", ".join(f"n{n} {v:.2f}" for n, v in means.items()))
check("±3π (n = 3) keeps the highest mean % of S0 (all NS, both orders)", ok3, "; ".join(det))

g100 = {(n, m): 100 * (ours(n, m, 13, 1.0)["S"] / ours(n, m, 13, 1.0)["S0"]).min()
        for n in PULSES for m in MODES}
bad = [f"n={n} {m} min {v:.2f} %" for (n, m), v in g100.items() if v < 99]
check("gap 100 %: every slice within 1 % of S0", not bad,
      "min S/S0: " + ", ".join(f"n{n} {m[:3]} {v:.2f}" for (n, m), v in g100.items()))

det, ok5 = [], True
for n in PULSES:
    for NS in NS_LIST:
        oi, os_ = ours(n, "interleaved", NS), ours(n, "sequential", NS)
        odd_dev = 100 * np.abs(oi["S"][oi["ks"] % 2 == 1] / oi["S0"] - 1).max()
        rest = os_["S"][os_["ks"] >= 2]
        spread = 100 * (rest.max() - rest.min()) / os_["S0"]
        ok5 &= odd_dev < 0.5 and spread < 0.5
        if NS == 13:
            det.append(f"n{n}: odd max dev {odd_dev:.2f} %, seq 2..13 spread {spread:.2f} %")
check("first pass: interleaved odd slices = S0 and sequential slices 2..NS equal "
      "(both within 0.5 % of S0, all NS)", ok5, "; ".join(det))

det, ok6 = [], True
for n in PULSES:
    pr, base = load_profiles(run_key(n, "sequential", 13, 0.2)), load_profiles(run_key(n))
    z, k = pr["z"], 7
    zk = pr["centres"][list(pr["ks"]).index(k)]
    ref = np.interp(z - zk, base["z"], base["profiles"][0])
    loss = ref - pr["profiles"][list(pr["ks"]).index(k)]
    h = P['thk'] / 2 + 1e-12
    lp = loss[(z - zk > 0) & (z - zk <= h)].sum()
    lm = loss[(z - zk < 0) & (z - zk >= -h)].sum()
    if n in (3, 4):
        ok6 &= lp > 5 * abs(lm)
    det.append(f"n{n}: +z {lp:.3f}, −z {lm:.3f}")
check("sequential damage on the +z side only for ±3π and ±4π (slice 7, loss vs single-slice "
      "profile, +z > 5×|−z|)", ok6, "; ".join(det))

det, ok7 = [], True
for n in PULSES:
    for mode in MODES:
        Ds = [ours(n, mode, NS)["D"] for NS in NS_LIST]
        ok7 &= Ds[-1] > Ds[0]
        det.append(f"n{n} {mode[:3]}: " + "→".join(f"{d:.2f}" for d in Ds))
check("dispersion rises with NS (D at NS 13 > D at NS 3)", ok7, "; ".join(det))
emit(f"\n{sum(checks)}/{len(checks)} checks pass.")

(CORE / "tables.md").write_text("\n".join(out) + "\n", encoding="utf-8")
print(f"\nsaved {CORE / 'tables.md'}")

# ---------------------------------------------------------------- figures
C = {2: "C0", 3: "C1", 4: "C2"}
LS = {"interleaved": "-", "sequential": "--"}
MK = {"interleaved": "o", "sequential": "s"}

fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 4.8))
for n in PULSES:
    for mode in MODES:
        o = [ours(n, mode, NS) for NS in NS_LIST]
        t = [theirs(n, mode, NS) for NS in NS_LIST]
        lab = f"±{n}π {mode[:3]}"
        a1.plot(NS_LIST, [x["mean"] for x in o], LS[mode], c=C[n], label=lab)
        a1.plot(NS_LIST, [x["mean"] for x in t], MK[mode], c=C[n], mfc="none")
        a2.plot(NS_LIST, [x["cv"] for x in o], LS[mode], c=C[n], label=lab)
        a2.plot(NS_LIST, [x["cv"] for x in t], MK[mode], c=C[n], mfc="none")
a1.set(xlabel="NS", ylabel="mean S / S0 (%)", title="Mean signal (lines: ours, open markers: paper)")
a2.set(xlabel="NS", ylabel="CV (%)", title="Slice-to-slice CV")
a1.legend(fontsize=7, ncol=2)
for a in (a1, a2):
    a.set_xticks(NS_LIST)
fig.tight_layout()
fig.savefig(FIG / "fig_signal_vs_NS.png", dpi=150)

fig, ax = plt.subplots(figsize=(7, 4.8))
for n in PULSES:
    for mode in MODES:
        ax.plot(NS_LIST, [ours(n, mode, NS)["DD0"] for NS in NS_LIST], LS[mode], c=C[n],
                label=f"±{n}π {mode[:3]}")
        ax.plot(NS_LIST, [theirs(n, mode, NS)["DD0"] for NS in NS_LIST], MK[mode], c=C[n], mfc="none")
ax.set(xlabel="NS", ylabel="D / D0", xticks=NS_LIST,
       title="Phase dispersion vs NS (lines: ours, open markers: paper)")
ax.legend(fontsize=7, ncol=2)
fig.tight_layout()
fig.savefig(FIG / "fig_dispersion_vs_NS.png", dpi=150)

fig, ax = plt.subplots(figsize=(12, 4.8))
groups = [(n, m) for n in PULSES for m in MODES]
x = np.arange(len(groups))
bars = [("ours 20 %", lambda n, m: ours(n, m, 13, 0.2)["mean"], "C0", None),
        ("paper 20 %", lambda n, m: theirs(n, m, 13, 0.2)["mean"], "C0", "//"),
        ("ours 100 %", lambda n, m: ours(n, m, 13, 1.0)["mean"], "C1", None),
        ("paper 100 %", lambda n, m: theirs(n, m, 13, 1.0)["mean"], "C1", "//")]
for i, (lab, f, c, hatch) in enumerate(bars):
    ax.bar(x + (i - 1.5) * 0.2, [f(n, m) for n, m in groups], 0.2, color=c,
           alpha=0.5 if hatch else 1, hatch=hatch, edgecolor="k", lw=0.3, label=lab)
ax.set(xticks=x, xticklabels=[f"±{n}π\n{m}" for n, m in groups], ylim=(80, 101),
       ylabel="mean S / S0 (%)", title="NS = 13: gap 20 % vs 100 %")
ax.legend(ncol=4, fontsize=8, loc="lower right")
fig.tight_layout()
fig.savefig(FIG / "fig_gap.png", dpi=150)

fig, axs = plt.subplots(1, 3, figsize=(15, 4.5), sharey=True)
for ax, n in zip(axs, PULSES):
    for j, mode in enumerate(("sequential", "interleaved")):
        o = ours(n, mode, 13)
        ax.bar(o["ks"] + (j - 0.5) * 0.4, 100 * o["S"] / o["S0"], 0.4, label=mode)
    ax.set(title=f"±{n}π, NS = 13, gap 20 %", xlabel="slice", xticks=range(1, 14))
axs[0].set(ylabel="S / S0 (%)", ylim=(75, 101))
axs[0].legend(loc="lower right")
fig.tight_layout()
fig.savefig(FIG / "fig_per_slice.png", dpi=150)

h = P['thk'] / 2 * 1e3
for n in PULSES:
    base = load_profiles(run_key(n))
    pi, ps = load_profiles(run_key(n, "interleaved", 13, 0.2)), load_profiles(run_key(n, "sequential", 13, 0.2))
    zm = pi["z"] * 1e3
    fig, axs = plt.subplots(1, 4, figsize=(18, 4.2), gridspec_kw=dict(width_ratios=[1, 2, 2, 1]))
    axs[0].axvspan(-h, h, color="0.9")
    axs[0].plot(base["z"] * 1e3, base["profiles"][0], c="k")
    axs[0].set(xlim=(-8, 8), title=f"±{n}π single slice", xlabel="z (mm)", ylabel="echo |Mxy|")
    for ax, pr, title in ((axs[1], pi, "interleaved"), (axs[2], ps, "sequential")):
        for k, prof in zip(pr["ks"], pr["profiles"]):
            ax.plot(zm, prof, lw=0.9, c=("C1" if k % 2 else "C0") if title == "interleaved"
                    else ("C3" if k == 1 else "C0"))
        ax.set(xlim=(-42, 42), ylim=(0, 0.95), title=f"{title}, NS = 13, gap 20 %", xlabel="z (mm)")
    i6 = list(pi["ks"]).index(6)
    c6 = pi["centres"][i6] * 1e3
    axs[3].axvspan(-h, h, color="0.9")
    axs[3].plot(base["z"] * 1e3, base["profiles"][0], c="gray", label="single")
    axs[3].plot(zm - c6, ps["profiles"][i6], c="C2", label="seq")
    axs[3].plot(zm - c6, pi["profiles"][i6], c="C0", label="int")
    axs[3].set(xlim=(-5, 5), title="slice 6", xlabel="z − z6 (mm)")
    axs[3].legend(fontsize=7, loc="lower center")
    fig.tight_layout()
    fig.savefig(FIG / f"fig_profiles_n{n}.png", dpi=150)
print(f"saved figures in {FIG}")
