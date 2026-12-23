"""Extension: model-based crosstalk correction with a mismatched model (Part B).
Idea: crosstalk multiplies each slice's signal by a factor r_k = S_k / S0 that the
simulation can predict. Dividing the measured signal by the predicted factor,
    S_k,corr = S_k,true / r_k,model,
undoes the crosstalk if the model matches the scanner. Here the "scanner" (truth) is
the same simulation with ONE parameter changed, so the residual shows how sensitive
the correction is to that error:
  T1:       tissue T1 differs from the 809 ms assumed (sets how much Mz recovers);
  b1_scale: transmit-field error, all flip angles scaled (changes how hard the
            neighbours' pulses hit, and the slice profiles);
  g:        the actual 180 gradient scale differs (changes the 180's band width).
Model = defaults (T1 809 ms, b1_scale 1, g = g_opt); first pass; NS 13; gap 20 %.
Metrics per case: CV of S_true (before) and of S_corr (after);
  bias = max_k |S_k,corr / S0_true - 1| (%); mean S_corr / S0_true (%).
Runs saved to results/ext/correction/runs (resumable; --force recomputes).
--n 2 or --n 3 runs only that pulse (to run the two in parallel).
Section B-steady (full call only): n = 3, the same correction in steady state
(n_TR = 6, last TR), model T1 809 ms, truth T1 600/1200/2000 ms, each with its own
steady-state single-slice baseline (runs shared with E5/E6 in results/ext/runs).
Run: .venv/Scripts/python.exe -m experiments.ext_correction [--n N] [--force]"""
import argparse
import json
import sys
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from src.bloch import P
from src.ext import ROOT, run_ext
from src.results_io import MODES
from src.runner import git_state
from src.sequence import load_g_opt, run_multislice

sys.stdout.reconfigure(encoding="utf-8")
ap = argparse.ArgumentParser()
ap.add_argument("--n", type=int, choices=(2, 3))
ap.add_argument("--force", action="store_true")
args = ap.parse_args()
OUT = ROOT / "results" / "ext" / "correction"
RUNS = OUT / "runs"
RUNS.mkdir(parents=True, exist_ok=True)
FIG = ROOT / "figures" / "ext"
FIG.mkdir(parents=True, exist_ok=True)
NS, GAP = 13, 0.2
PULSES = (args.n,) if args.n else (2, 3)
G_OPT = {n: load_g_opt(n, P) for n in (2, 3)}


def cases(n):
    """[(key, label, type, settings)]; settings = dict(T1 (s), b1, g) of the truth."""
    g0 = G_OPT[n]
    base = dict(T1=P['T1'], b1=1.0, g=g0)
    out = [("matched", "matched", "matched", base)]
    out += [(f"T1_{t}", f"T1 {t} ms", "T1", dict(base, T1=t / 1000)) for t in (600, 1200, 2000)]
    out += [(f"b1_{b:.2f}", f"B1 x{b:.1f}", "B1", dict(base, b1=b)) for b in (0.9, 1.1)]
    out += [(f"g_{g0 + d:.3f}", f"g {'+' if d > 0 else '-'}0.05 ({g0 + d:.3f})", "g", dict(base, g=round(g0 + d, 6)))
            for d in (-0.05, 0.05)]
    if n == 2:
        out.append(("g_0.525", "g 0.525 (paper fit)", "g", dict(base, g=0.525)))
    return out


def run(n, mode, key, st):
    """One simulation (mode None = single-slice baseline) with the given settings."""
    name = f"n{n}_{mode or 'single'}_{key}"
    path = RUNS / f"{name}.json"
    if path.exists() and not args.force:
        return json.loads(path.read_text())
    t0 = time.perf_counter()
    Pt = dict(P, T1=st["T1"])
    r = run_multislice(1 if mode is None else NS, GAP, n, mode or "sequential", st["g"], Pt,
                       b1_scale=st["b1"])
    data = dict(key=name, n=n, mode=mode or "single", NS=1 if mode is None else NS, gap=GAP,
                truth=st, per_slice={str(k): [S, D] for k, (S, D) in r["per_tr"][0].items()},
                params=dict(P=Pt, K=4, n_TR=1, spoil=True, rf="frame"),
                git=git_state(), runtime_s=round(time.perf_counter() - t0, 2),
                finished=time.strftime("%Y-%m-%d %H:%M:%S"))
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=1))
    tmp.replace(path)
    print(f"  done  {name} ({data['runtime_s']:.0f} s)", flush=True)
    return data


def S_of(d):
    ks = sorted(int(k) for k in d["per_slice"])
    return np.array([d["per_slice"][str(k)][0] for k in ks])


def cv(x):
    return 100 * x.std(ddof=1) / x.mean()


t_start = time.perf_counter()
rows, curves = [], {}
for n in PULSES:
    model_base = run(n, None, "matched", cases(n)[0][3])
    for key, label, typ, st in cases(n):
        base = run(n, None, key, st)
        S0_true = S_of(base)[0]
        for m in MODES:
            model = run(n, m, "matched", cases(n)[0][3])
            r_model = S_of(model) / S_of(model_base)[0]          # predicted crosstalk factors
            S_true = S_of(run(n, m, key, st))
            S_corr = S_true / r_model                             # corrected signal
            rel = S_corr / S0_true
            rows.append(dict(n=n, order=m, key=key, label=label, type=typ,
                             cv_before=float(cv(S_true)), cv_after=float(cv(S_corr)),
                             bias=float(100 * np.max(np.abs(rel - 1))), mean=float(100 * rel.mean())))
            curves[n, m, key] = (S_true / S0_true, rel, r_model)
print(f"runtime this call: {time.perf_counter() - t_start:.0f} s\n")
if args.n:
    sys.exit(0)

print("Correction with a mismatched model: S_corr = S_true / r_model "
      "(NS 13, gap 20 %, first pass)")
print(f"{'n':>2} {'order':<11} {'mismatch':<22} {'CV before':>9}    {'CV after':>8} {'bias %':>7} {'mean %':>7}")
for n in PULSES:
    for r in sorted((r for r in rows if r["n"] == n), key=lambda r: r["bias"]):
        print(f"{n:2d} {r['order']:<11} {r['label']:<22} {r['cv_before']:9.2f} -> {r['cv_after']:8.3f}"
              f" {r['bias']:7.2f} {r['mean']:7.2f}")
    print()

print("Verdicts (absorbed = residual CV < 0.5 % in every case of that type, n = 2 and 3, both orders):")
verdicts = {}
for typ, what in (("matched", "Matched model"), ("T1", "T1 mismatch (600-2000 ms vs 809)"),
                  ("B1", "B1 error (x0.9, x1.1)"), ("g", "180-gradient mismatch (g_opt +-0.05, 0.525)")):
    sel = [r for r in rows if r["type"] == typ]
    worst = max(sel, key=lambda r: r["cv_after"])
    wb = max(sel, key=lambda r: r["bias"])
    ok = bool(worst["cv_after"] < 0.5)
    groups = [(n, m) for n in PULSES for m in MODES]
    absorbed_in = [f"n={n} {m[:3]}" for n, m in groups
                   if max(r["cv_after"] for r in sel if r["n"] == n and r["order"] == m) < 0.5]
    verdicts[typ] = dict(absorbed=ok, absorbed_in=absorbed_in, max_cv_after=float(worst["cv_after"]),
                         max_bias=float(wb["bias"]))
    print(f"- {what}: {'ABSORBED' if ok else 'NOT absorbed'}; residual CV at most "
          f"{worst['cv_after']:.2f} % (n={worst['n']} {worst['order']}, {worst['label']}), "
          f"bias at most {wb['bias']:.2f} % (n={wb['n']} {wb['order']}, {wb['label']}); "
          f"absorbed in: {', '.join(absorbed_in) or 'none'}.")

# Figure 1: residual CV after correction, grouped by mismatch.
labels = ["matched", "T1 600", "T1 1200", "T1 2000", "B1 x0.9", "B1 x1.1",
          "g_opt - 0.05", "g_opt + 0.05", "g 0.525 (n=2)"]
keyfn = {2: [k for k, *_ in cases(2)], 3: [k for k, *_ in cases(3)] + [None]}
fig, ax = plt.subplots(figsize=(12, 4.5))
w = 0.2
for j, (n, m) in enumerate([(n, m) for n in (2, 3) for m in MODES]):
    vals = []
    for key in keyfn[n]:
        r = next((r for r in rows if r["n"] == n and r["order"] == m and r["key"] == key), None)
        vals.append(r["cv_after"] if r else np.nan)
    ax.bar(np.arange(len(labels)) + (j - 1.5) * w, vals, w, label=f"n = {n}, {m}")
ax.axhline(0.5, color="k", ls="--", lw=0.8, label="0.5 % (absorbed)")
ax.set_xticks(np.arange(len(labels)))
ax.set_xticklabels(labels)
ax.set_ylabel("CV after correction (%)")
ax.set_title("Residual non-uniformity after model-based correction (model: T1 809 ms, B1 x1, g = g_opt)")
ax.grid(alpha=0.3, axis="y")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "correction_residual.png", dpi=150)

# Figure 2: the worst case (largest bias), per slice before and after.
wr = max(rows, key=lambda r: r["bias"])
before, after, r_model = curves[wr["n"], wr["order"], wr["key"]]
ks = np.arange(1, NS + 1)
fig, ax = plt.subplots(figsize=(8, 4.3))
ax.plot(ks, 100 * before, "o-", label="before: S_true / S0_true")
ax.plot(ks, 100 * after, "s-", label="after: S_corr / S0_true")
ax.plot(ks, 100 * r_model, "x:", color="gray", label="model factor r_k (%)")
ax.axhline(100, color="k", lw=0.6)
ax.set_xticks(ks)
ax.set_xlabel("slice number")
ax.set_ylabel("% of the true single-slice signal")
ax.set_title(f"Worst case: n = {wr['n']}, {wr['order']}, truth {wr['label']} "
             f"(bias {wr['bias']:.1f} %, CV {wr['cv_before']:.1f} -> {wr['cv_after']:.1f} %)", fontsize=10)
ax.grid(alpha=0.3)
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "correction_example.png", dpi=150)
print(f"\nfigures: {FIG / 'correction_residual.png'}, {FIG / 'correction_example.png'}")


# ---- Section B-steady: the T1 correction in steady state (n = 3, n_TR = 6, last TR) ----
# In steady state every slice starts each TR from a partly recovered Mz, and the
# neighbours' saturation from the previous TR also counts, so the crosstalk factors
# depend on T1 through more recovery intervals than in the first pass.
N_SS, NTR = 3, 6
print("\nB-steady: n = 3, NS 13, gap 20 %, n_TR = 6 (last TR); model T1 809 ms, all in steady state")
g3 = G_OPT[N_SS]
ss_run = lambda T1, mode: run_ext(N_SS, mode, 1 if mode is None else NS, None if mode is None else GAP,
                                  g3, dict(P, T1=T1 / 1000), NTR, args.force)[0]
last_S = lambda d: np.array([d["per_tr"][-1][str(k)][0] for k in range(1, NS + 1)])
m_base = ss_run(809, None)["per_tr"][-1]["1"][0]
steady = []
for T1 in (600, 1200, 2000):
    S0_true = ss_run(T1, None)["per_tr"][-1]["1"][0]
    for m in MODES:
        r_model = last_S(ss_run(809, m)) / m_base
        S_true = last_S(ss_run(T1, m))
        rel = S_true / r_model / S0_true
        steady.append(dict(n=N_SS, order=m, key=f"T1_{T1}", label=f"T1 {T1} ms",
                           cv_before=float(cv(S_true)), cv_after=float(cv(S_true / r_model)),
                           bias=float(100 * np.max(np.abs(rel - 1))), mean=float(100 * rel.mean())))
print(f"{'order':<11} {'truth':<11} {'':<12} {'CV before':>9}    {'CV after':>8} {'bias %':>7} {'mean %':>7}")
for m in MODES:
    for T1 in (600, 1200, 2000):
        for lab, src in (("first pass", rows), ("steady TR 6", steady)):
            r = next(r for r in src if r["n"] == N_SS and r["order"] == m and r["key"] == f"T1_{T1}")
            print(f"{m:<11} {f'T1 {T1} ms':<11} {lab:<12} {r['cv_before']:9.2f} -> {r['cv_after']:8.3f}"
                  f" {r['bias']:7.2f} {r['mean']:7.2f}")
ss_ok = {m: max(r["cv_after"] for r in steady if r["order"] == m) for m in MODES}
for m in MODES:
    print(f"- {m}: residual CV in steady state at most {ss_ok[m]:.3f} % -> "
          f"{'T1 errors still ABSORBED' if ss_ok[m] < 0.5 else 'T1 errors NOT absorbed'} (< 0.5 %).")
(OUT / "summary.json").write_text(json.dumps(dict(rows=rows, verdicts=verdicts, steady=steady,
                                                  steady_max_cv_after=ss_ok), indent=1))
