"""Stage 6: acquisition order (sequential vs interleaved), first pass, spoil on, K = 4.
Run from the project root: .venv/Scripts/python.exe -m experiments.stage6_order"""
import json
import time
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from src.bloch import P
from src.metrics import summarise
from src.sequence import K, Z_MULTI, load_g_opt, read_g180, run_multislice

ROOT = Path(__file__).resolve().parent.parent
GAP, MODES = 0.2, ("sequential", "interleaved")
PAPER_A = {(3, "sequential"): 97.23, (3, "interleaved"): 97.24,
           (13, "sequential"): 96.10, (13, "interleaved"): 96.91}
PAPER_B = {"sequential": (90.26, 3.09), "interleaved": (92.73, 8.40)}
t_start = time.perf_counter()
store = dict(params=dict(P=P, gap=GAP, K=K, n_TR=1, spoil=True,
                         grid=dict(z_min_m=float(Z_MULTI[0]), z_max_m=float(Z_MULTI[-1]),
                                   dz_m=round(float(Z_MULTI[1] - Z_MULTI[0]), 12))),
             runs=[])


def timed_run(NS, n, mode, g, **kw):
    t0 = time.perf_counter()
    r = run_multislice(NS, GAP, n, mode, g, P, **kw)
    r["runtime"] = time.perf_counter() - t0
    return r


def classes(s, mode):
    """(clean, damaged) class values as % of S0."""
    return (s["odd_pct"], s["even_pct"]) if mode == "interleaved" else (None, s["rest_pct"])


def record(n, g, NS, mode, r, S0):
    store["runs"].append(dict(n=n, g=g, NS=NS, mode=mode, S0=S0, runtime_s=round(r["runtime"], 2),
                              per_slice={str(k): dict(S=S, S_pct=100 * S / S0, D=D)
                                         for k, (S, D) in r["per_tr"][0].items()}))


def paper_damaged(NS, mode, mean):
    """Damaged-class value implied by the paper's mean, if the clean class is at 100 %."""
    n_clean = (NS + 1) // 2 if mode == "interleaved" else 1
    return (NS * mean - 100 * n_clean) / (NS - n_clean)


# ---------------------------------------------------------------- A: n = 3
n, g = 3, load_g_opt(3, P)
ref3 = timed_run(1, n, "sequential", g)
S0 = ref3["per_tr"][0][1][0]
print(f"A. n = 3, g = {g}, gap {GAP:.0%}, S0 = {S0:.4f}")
print(f"{'NS':>3} {'order':>12} {'mean %':>7} {'SD':>7} {'CV %':>6} {'clean %':>8} "
      f"{'damaged %':>9} | {'paper mean':>10} {'paper dmg':>9} | {'time':>6}")
runs3 = {}
for NS in (3, 5, 7, 13):
    for mode in MODES:
        r = timed_run(NS, n, mode, g, snapshot_before=(NS == 13 and mode == "interleaved"))
        runs3[NS, mode] = r
        record(n, g, NS, mode, r, S0)
        s = summarise(r["per_tr"][0], S0)
        clean, dmg = classes(s, mode)
        if mode == "sequential":
            clean = 100 * r["per_tr"][0][1][0] / S0
        pm = PAPER_A.get((NS, mode))
        ptxt = f"{pm:10.2f} {paper_damaged(NS, mode, pm):9.2f}" if pm else f"{'-':>10} {'-':>9}"
        print(f"{NS:3d} {mode:>12} {s['mean_pct']:7.3f} {s['sd']:7.4f} {s['cv_pct']:6.3f} "
              f"{clean:8.3f} {dmg:9.3f} | {ptxt} | {r['runtime']:5.1f}s")
print("(clean/damaged: sequential = slice 1 / slices 2..NS; interleaved = odd / even)")

# ---------------------------------------------------------------- B: n = 2
print("\nB. n = 2, NS = 13")
print(f"{'g':>6} {'order':>12} {'mean %':>7} {'CV %':>6} | {'paper mean':>10} {'paper CV':>8} | {'time':>6}")
d = read_g180()
for label, g2 in (("g_opt", load_g_opt(2, P)), ("paper match", d["n2_paper_match"]["g"])):
    S0_2 = timed_run(1, 2, "sequential", g2)["per_tr"][0][1][0]
    for mode in MODES:
        r = timed_run(13, 2, mode, g2)
        record(2, g2, 13, mode, r, S0_2)
        s = summarise(r["per_tr"][0], S0_2)
        pm, pcv = PAPER_B[mode]
        print(f"{g2:6.3f} {mode:>12} {s['mean_pct']:7.3f} {s['cv_pct']:6.3f} | "
              f"{pm:10.2f} {pcv:8.2f} | {r['runtime']:5.1f}s   ({label})")

out = ROOT / "results" / "stage6_order.json"
out.write_text(json.dumps(store, indent=1))
print(f"\nsaved {out}")

# ---------------------------------------------------------------- figures (n = 3, NS = 13)
seq, inter = runs3[13, "sequential"], runs3[13, "interleaved"]
ks = np.arange(1, 14)
zm, h = Z_MULTI * 1e3, P['thk'] / 2 * 1e3
cz = {k: c * 1e3 for k, c in inter["centres"].items()}


def pct(r):
    return np.array([100 * r["per_tr"][0][k][0] / S0 for k in ks])


# C: per-slice signal for both orders.
fig, ax = plt.subplots(figsize=(10, 4.5))
ax.bar(ks - 0.2, pct(seq), 0.4, label="sequential")
ax.bar(ks + 0.2, pct(inter), 0.4, label="interleaved")
ax.set(xticks=ks, xlabel="slice", ylabel="S / S0 (%)", ylim=(85, 101),
       title="Per-slice signal, n = 3, NS = 13, gap 20 %, first pass")
ax.legend(loc="lower right")
fig.tight_layout()
fig.savefig(ROOT / "figures" / "stage6_per_slice.png", dpi=150)


def shade(ax, ytext):
    for k, c in cz.items():
        ax.axvspan(c - h, c + h, color="0.9", zorder=0)
        ax.text(c, ytext, str(k), ha="center", va="bottom", fontsize=8)


# D: Mz before slices 6 and 7, interleaved. All odd slices are already done, so
# slice 6 starts with both neighbours (5 and 7) dented, and slice 7 is itself saturated.
fig, ax = plt.subplots(figsize=(11, 4.5))
shade(ax, 1.02)
mz6, mz7 = inter["mz_before"][6], inter["mz_before"][7]
ax.plot(zm, mz6, label="before slice 6")
ax.plot(zm, mz7, "--", label="before slice 7")
ax.set(xlim=(-42, 42), ylim=(min(mz6.min(), mz7.min()) - 0.05, 1.1), xlabel="z (mm)",
       ylabel="voxel-averaged Mz", title="Mz before slices 6 and 7 (n = 3, gap 20 %, interleaved)")
ax.legend(loc="lower left")
fig.tight_layout()
fig.savefig(ROOT / "figures" / "stage6_mz_interleaved.png", dpi=150)

# E: interleaved echo profiles (odd clean, even damaged on both edges), and slice 6
# for both orders vs the single-slice profile.
fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 4.5), gridspec_kw=dict(width_ratios=[2, 1]))
shade(a1, 0.87)
for k in ks:
    a1.plot(zm, inter["profiles"][k], c="C1" if k % 2 else "C0", lw=1,
            label={1: "odd slices", 2: "even slices"}.get(k))
a1.set(xlim=(-42, 42), ylim=(0, 0.95), xlabel="z (mm)", ylabel="echo |Mxy|",
       title="Interleaved, all 13 echo profiles")
a1.legend(loc="lower left")
c6 = inter["centres"][6] * 1e3
a2.axvspan(-h, h, color="0.9")
a2.plot(zm, ref3["profiles"][1], c="gray", label="single slice")
a2.plot(zm - c6, seq["profiles"][6], c="C2", label="slice 6, sequential")
a2.plot(zm - c6, inter["profiles"][6], c="C0", label="slice 6, interleaved")
a2.set(xlim=(-5, 5), xlabel="z - z_6 (mm)", title="Slice 6 vs single slice")
a2.legend(loc="lower center", fontsize=8)
fig.tight_layout()
fig.savefig(ROOT / "figures" / "stage6_profiles.png", dpi=150)
print("saved figures/stage6_per_slice.png, stage6_mz_interleaved.png, stage6_profiles.png")
print(f"total runtime: {time.perf_counter() - t_start:.0f} s")
