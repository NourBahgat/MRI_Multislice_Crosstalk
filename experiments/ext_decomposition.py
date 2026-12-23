"""Extension: crosstalk decomposition, 90 vs 180. A neighbour damages the target slice
in two ways: its 90's sidelobes tip some of the target's Mz, and its wide 180 band
inverts part of it. To separate them, the neighbours play only one pulse:
  '90only'  - every slice except the target plays only its 90 (180 RF skipped);
  '180only' - only its 180 (90 RF skipped);
  'full'    - normal sequence.
The target always plays its full sequence, and skipped pulses keep their gradients
and time (skip_rf), so only the RF that hits the target changes.
Target: slice 7 (sequential: 6 slices before it) or slice 6 (interleaved: an even
slice; both its neighbours 5 and 7 were excited 6 and 5 slots before).
loss_x = 100 * (1 - S_target / S0), in % of the single-slice S0 of the same pulse.
180 share = loss_180 / (loss_90 + loss_180); interaction = loss_full - (loss_90 + loss_180).
Runs: n = 2, 3, 4; both orders; NS 13; gap 20 %; first pass; saved to
results/ext/decomp/runs (resumable; --force); target Mz(z) before the target is
excited in results/ext/decomp/mz. --n N runs one pulse only (for parallel runs).
Run: .venv/Scripts/python.exe -m experiments.ext_decomposition [--n N] [--force]"""
import argparse
import json
import sys
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from src.bloch import P
from src.ext import ROOT
from src.results_io import MODES, PULSES, load_run, run_key
from src.runner import git_state
from src.sequence import K, load_g_opt, run_multislice, slice_centres

sys.stdout.reconfigure(encoding="utf-8")
ap = argparse.ArgumentParser()
ap.add_argument("--n", type=int, choices=PULSES)
ap.add_argument("--force", action="store_true")
args = ap.parse_args()
OUT = ROOT / "results" / "ext" / "decomp"
RUNS, MZ = OUT / "runs", OUT / "mz"
RUNS.mkdir(parents=True, exist_ok=True)
MZ.mkdir(parents=True, exist_ok=True)
FIG = ROOT / "figures" / "ext"
FIG.mkdir(parents=True, exist_ok=True)
NS, GAP = 13, 0.2
TARGET = {"sequential": 7, "interleaved": 6}
NMODES = ("full", "90only", "180only")


def run(n, mode, nmode):
    """mode None = single-slice baseline. Returns the saved dict."""
    name = f"n{n}_single" if mode is None else f"n{n}_{mode}_{nmode}"
    path = RUNS / f"{name}.json"
    if path.exists() and not args.force:
        return json.loads(path.read_text())
    t0 = time.perf_counter()
    g = load_g_opt(n, P)
    if mode is None:
        r = run_multislice(1, GAP, n, "sequential", g, P)
        tgt = 1
    else:
        tgt = TARGET[mode]
        # non-target slices with a skipped pulse have no echo (S = 0, D undefined): silence
        # the divide warnings from their metrics; the target is always complete
        with np.errstate(divide="ignore", invalid="ignore"):
            r = run_multislice(NS, GAP, n, mode, g, P, neighbour_mode=nmode, target=tgt,
                               snapshot_before=True)
        np.savez_compressed(MZ / f"{name}.npz", z=r["z"], mz=r["mz_before"][tgt],
                            zk=r["centres"][tgt])
    data = dict(key=name, n=n, mode=mode or "single", neighbour_mode=nmode, target=tgt, g=g,
                S_target=r["per_tr"][0][tgt][0], D_target=r["per_tr"][0][tgt][1],
                per_slice={str(k): list(v) for k, v in r["per_tr"][0].items()},
                params=dict(P=P, K=K, n_TR=1, spoil=True, rf="frame", NS=NS, gap=GAP),
                git=git_state(), runtime_s=round(time.perf_counter() - t0, 2),
                finished=time.strftime("%Y-%m-%d %H:%M:%S"))
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=1))
    tmp.replace(path)
    print(f"  done  {name} ({data['runtime_s']:.0f} s)", flush=True)
    return data


t_start = time.perf_counter()
res = {}
for n in ((args.n,) if args.n else PULSES):
    S0 = run(n, None, None)["S_target"]
    for m in MODES:
        for nm in NMODES:
            res[n, m, nm] = 100 * (1 - run(n, m, nm)["S_target"] / S0)
print(f"runtime this call: {time.perf_counter() - t_start:.0f} s\n")
if args.n:
    sys.exit(0)

# consistency: the 'full' runs are the core runs
dev = max(abs(run(n, m, "full")["S_target"] - load_run(run_key(n, m, NS, GAP))["per_slice"][str(TARGET[m])]["S"])
          for n in PULSES for m in MODES)
print(f"'full' target signal vs results/core: max |difference| = {dev:.2e}\n")

print("Crosstalk loss on the target slice, % of the single-slice S0 "
      "(sequential: slice 7; interleaved: slice 6)")
print(f"{'n':>2} {'order':<11} {'loss_full':>9} {'loss_90':>8} {'loss_180':>8} {'180 share':>9} {'interaction':>11}")
rows = []
for n in PULSES:
    for m in MODES:
        lf, l9, l18 = (res[n, m, x] for x in NMODES)
        share, inter = l18 / (l9 + l18), lf - (l9 + l18)
        rows.append(dict(n=n, order=m, target=TARGET[m], loss_full=lf, loss_90=l9, loss_180=l18,
                         share_180=share, interaction=inter))
        print(f"{n:2d} {m:<11} {lf:9.3f} {l9:8.3f} {l18:8.3f} {100 * share:8.1f}% {inter:11.3f}")
(OUT / "summary.json").write_text(json.dumps(rows, indent=1))

# Figure 1: stacked bars of loss_90 + loss_180 with loss_full marked.
fig, ax = plt.subplots(figsize=(9, 4.5))
x = np.arange(len(rows))
l9 = np.array([r["loss_90"] for r in rows])
l18 = np.array([r["loss_180"] for r in rows])
ax.bar(x, l9, 0.6, label="loss from the neighbours' 90s (90only)", color="C0")
ax.bar(x, l18, 0.6, bottom=l9, label="loss from the neighbours' 180s (180only)", color="C3")
ax.plot(x, [r["loss_full"] for r in rows], "k_", ms=28, mew=2.5, label="loss_full (both)")
for xi, r in zip(x, rows):
    ax.text(xi, r["loss_90"] + r["loss_180"] + 0.3, f"{100 * r['share_180']:.0f} %", ha="center", fontsize=8)
ax.set_xticks(x)
ax.set_xticklabels([f"n = {r['n']}\n{r['order'][:3]} (sl. {r['target']})" for r in rows])
ax.set_ylabel("signal loss on the target, % of S0")
ax.set_title("Crosstalk decomposition (NS 13, gap 20 %, first pass); label = 180° share")
ax.grid(alpha=0.3, axis="y")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "decomposition.png", dpi=150)

# Figure 2: Mz(z) just before the target is excited, n = 3 sequential, three modes.
fig, ax = plt.subplots(figsize=(9, 4.3))
cent = slice_centres(NS, GAP, P["thk"])
for nm, st in zip(NMODES, ("k-", "C0--", "C3-.")):
    with np.load(MZ / f"n3_sequential_{nm}.npz") as f:
        z, mz, zk = f["z"], f["mz"], float(f["zk"])
    ax.plot(1e3 * z, mz, st, label={"full": "full (both pulses)", "90only": "neighbours: 90 only",
                                    "180only": "neighbours: 180 only"}[nm])
ax.axvspan(1e3 * (zk - P["thk"] / 2), 1e3 * (zk + P["thk"] / 2), color="C2", alpha=0.15,
           label="target slice 7")
for k in (5, 6, 8):
    ax.axvline(1e3 * cent[k], color="gray", lw=0.6, ls=":")
    ax.text(1e3 * cent[k], 1.005, f"sl. {k}", ha="center", fontsize=8, color="gray")
ax.set_xlim(1e3 * (zk - 2.2 * P["thk"] * 1.2), 1e3 * (zk + 2.6 * P["thk"] * 1.2))
ax.set_xlabel("z (mm)")
ax.set_ylabel("Mz / M0 (voxel average)")
ax.set_title("n = 3, sequential: Mz(z) just before slice 7 is excited")
ax.grid(alpha=0.3)
ax.legend(fontsize=8, loc="lower left")
fig.tight_layout()
fig.savefig(FIG / "decomposition_mz_n3_seq.png", dpi=150)
print(f"\nfigures: {FIG / 'decomposition.png'}, {FIG / 'decomposition_mz_n3_seq.png'}")
