"""Extension: digital phantom with three tissues side by side (CSF, gray, white matter).
Part A (runs R1-R3): one simulated column per tissue, b1_scale = 1, +-3pi, NS 13, gap 20 %,
both orders. Every run lasts N_TR = 20 TRs and every TR is saved, so one run gives
  the first pass (TR 1), the proposal's steady-state point (TR 6) and a check of whether
  each tissue has really settled (TR 20; CSF, with T1 = 4.3 s, has not by TR 6).
Each column has its own single-slice baseline S0 (same tissue, B1 and TR number).
Correction (R3): S_corr = S_k / r_k with r_k = S_k / S0 of the gray-matter, B1 = 1 column
at the same order and TR, i.e. one shared model for every tissue.
One file per column in results/ext/phantom/runs (resumable; --force recomputes).
Run: python -m experiments.ext_phantom [--force] [--workers N]"""
import argparse
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

from src.bloch import P
from src.ext import EXT
from src.phantom import TISSUES, part_a_columns
from src.results_io import MODES
from src.runner import git_state
from src.sequence import K, Z_MULTI, g180_key, g180_settings, load_g_opt, run_multislice

OUT = EXT / "phantom"
RUNS = OUT / "runs"
N, NS, GAP, N_TR = 3, 13, 0.2, 20
G = load_g_opt(N, P)                    # a property of the pulse, the same for every tissue


def col_key(mode, col, n_TR=N_TR):
    """e.g. 'n3_interleaved_NS13_gap20_nTR20_CSF_b1_1.0000' ('n3_single_...' = baseline)."""
    head = f"n{N}_single" if mode is None else f"n{N}_{mode}_NS{NS}_gap{round(GAP * 100)}"
    return f"{head}_nTR{n_TR}_{col['tissue']}_b1_{col['b1_scale']:.4f}"


def run_chunk(mode, columns, n_TR=N_TR):
    """Simulate a few columns in one call and save one file per column."""
    t0 = time.perf_counter()
    r = run_multislice(1 if mode is None else NS, GAP, N, mode or "sequential", G, P,
                       n_TR=n_TR, columns=columns)
    runtime = time.perf_counter() - t0
    for col, res in zip(columns, r["columns"]):
        key = col_key(mode, col, n_TR)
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
    return [col_key(mode, c, n_TR) for c in columns], runtime


def run_all(columns, chunk, workers, force=False):
    """Run every missing (order or baseline, column); chunk columns share one call."""
    RUNS.mkdir(parents=True, exist_ok=True)
    jobs = []
    for mode in (*MODES, None):
        todo = [c for c in columns if force or not (RUNS / f"{col_key(mode, c)}.json").exists()]
        jobs += [(mode, todo[i:i + chunk]) for i in range(0, len(todo), chunk)]
    print(f"{len(jobs)} simulations to run", flush=True)
    if jobs:
        with ProcessPoolExecutor(workers) as ex:
            for f in as_completed([ex.submit(run_chunk, *j) for j in jobs]):
                keys, s = f.result()
                print(f"  done ({s:.0f} s)  {', '.join(keys)}", flush=True)


def load(mode, col):
    return json.loads((RUNS / f"{col_key(mode, col)}.json").read_text())


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    ap = argparse.ArgumentParser()
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--workers", type=int, default=6)
    args = ap.parse_args()
    t0 = time.perf_counter()
    run_all(part_a_columns(), 1, args.workers, args.force)
    print(f"runtime this call: {time.perf_counter() - t0:.0f} s")
