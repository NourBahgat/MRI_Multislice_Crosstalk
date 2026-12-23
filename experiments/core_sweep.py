"""Core sweep for reproducing the paper's Tables 1-4. 33 runs:
  3 single-slice baselines (NS = 1, one per n)
  n in (2, 3, 4) x NS in (3, 5, 7, 13) x order, gap 20 %   (24 runs)
  n x order at NS = 13, gap 100 %                           (6 runs)
First pass (n_TR = 1), spoiler on, K = 4, g = g_opt from results/g180.json.
Each run is saved to results/core/runs/<key>.json. Runs whose file already exists
are skipped, so the sweep can be resumed; --force recomputes them.
--set paper_fit: only the baselines and NS = 13 runs, with g from the "paper_fit_rule"
entry of results/g180.json, saved under results/core_fit/.
Run from the project root: .venv/Scripts/python.exe -m experiments.core_sweep [--force] [--set paper_fit]"""
import argparse
import json
import subprocess
import time

import numpy as np

from src.bloch import P
from src.results_io import RUNS, PROFILES, ROOT, NS_LIST, MODES, PULSES, run_key
from src.sequence import K, Z_MULTI, g180_key, g180_settings, load_g_opt, read_g180, run_multislice

ap = argparse.ArgumentParser()
ap.add_argument("--force", action="store_true", help="recompute runs that already exist")
ap.add_argument("--set", default="default", choices=("default", "paper_fit"),
                help="which g values: g_opt (default) or the paper_fit_rule set")
args = ap.parse_args()
if args.set == "paper_fit":
    RUNS, PROFILES = ROOT / "results" / "core_fit" / "runs", ROOT / "results" / "core_fit" / "profiles"
    G_SET = {n: read_g180()["paper_fit_rule"]["g"][str(n)] for n in PULSES}
else:
    G_SET = {n: load_g_opt(n, P) for n in PULSES}
RUNS.mkdir(parents=True, exist_ok=True)
PROFILES.mkdir(parents=True, exist_ok=True)


def git_state():
    def git(*a):
        return subprocess.run(["git", *a], cwd=ROOT, capture_output=True, text=True).stdout.strip()
    return dict(commit=git("rev-parse", "HEAD"), dirty=bool(git("status", "--porcelain", "--untracked-files=no")))


GIT = git_state()
PARAMS = dict(P=P, K=K, n_TR=1, spoil=True, window="none", rephase_frac=0.5,
              grid=dict(z_min_m=float(Z_MULTI[0]), z_max_m=float(Z_MULTI[-1]),
                        dz_m=round(float(Z_MULTI[1] - Z_MULTI[0]), 12), nz=int(Z_MULTI.size)))


def save_json(path, data):
    tmp = path.with_suffix(".tmp")       # write then rename: no half-written files
    tmp.write_text(json.dumps(data, indent=1))
    tmp.replace(path)


def do_run(n, mode, NS, gap, baseline=None):
    """Run one configuration (or the NS = 1 baseline when mode is None) and save it."""
    key = run_key(n, mode, NS, gap)
    path = RUNS / f"{key}.json"
    if path.exists() and not args.force:
        print(f"  skip  {key} (exists)", flush=True)
        return json.loads(path.read_text())
    g = G_SET[n]
    t0 = time.perf_counter()
    r = run_multislice(1 if mode is None else NS, gap if gap else 0.2, n,
                       mode or "sequential", g, P)
    runtime = time.perf_counter() - t0
    res = r["per_tr"][0]
    if mode is None:                    # the baseline is its own reference
        S0, D0 = res[1]
    else:
        S0, D0 = baseline["S0"], baseline["D0"]
    data = dict(key=key, n=n, mode=mode or "single", NS=1 if mode is None else NS,
                gap=gap, g=g, g_set=args.set, g180_key=g180_key(g180_settings(n, P)),
                S0=S0, D0=D0, baseline_key=run_key(n),
                order=[int(k) for k in res],
                per_slice={str(k): dict(S=S, D=D, S_pct=100 * S / S0, z_centre_m=r["centres"][k])
                           for k, (S, D) in res.items()},
                params=PARAMS, git=GIT, runtime_s=round(runtime, 2),
                finished=time.strftime("%Y-%m-%d %H:%M:%S"))
    save_json(path, data)
    if mode is None or NS == 13:        # echo profiles for the figures
        ks = sorted(r["profiles"])
        np.savez_compressed(PROFILES / f"{key}.npz", z=r["z"], ks=np.array(ks),
                            centres=np.array([r["centres"][k] for k in ks]),
                            profiles=np.array([r["profiles"][k] for k in ks]))
    print(f"  done  {key}: {runtime:.1f} s", flush=True)
    return data


plan = [(n, None, 1, None) for n in PULSES]
plan += [(n, m, NS, 0.2) for n in PULSES for NS in (NS_LIST if args.set == "default" else (13,))
         for m in MODES]
plan += [(n, m, 13, 1.0) for n in PULSES for m in MODES]
print(f"{len(plan)} runs; git {GIT['commit'][:8]}{' (dirty)' if GIT['dirty'] else ''}", flush=True)
t_start = time.perf_counter()
baselines = {}
for i, (n, mode, NS, gap) in enumerate(plan, 1):
    print(f"[{i:2d}/{len(plan)}]", end="", flush=True)
    d = do_run(n, mode, NS, gap, baselines.get(n))
    if mode is None:
        baselines[n] = d
print(f"total runtime: {time.perf_counter() - t_start:.0f} s", flush=True)
