"""Runs for the extensions (Stage 11b): multislice over several TRs with any T1.
Every TR's per-slice S and D (nominal region) is saved, so convergence to the steady
state can be followed. Each multislice run has its own single-slice baseline made with
the same P (T1) and the same n_TR; metrics at TR i are normalised to the baseline's
S0 at TR i (the single slice is itself partly saturated after TR 1 when TR < ~5 T1)."""
import json
import time
from pathlib import Path

from src.metrics import summarise
from src.runner import git_state
from src.sequence import K, g180_key, g180_settings, run_multislice

ROOT = Path(__file__).resolve().parent.parent
EXT = ROOT / "results" / "ext"
EXT_RUNS = EXT / "runs"


def ext_key(n, mode, NS, gap, n_TR, T1):
    """e.g. 'n3_interleaved_NS13_gap20_nTR6_T1809' or 'n3_single_nTR6_T1809' (T1 in ms)."""
    tail = f"nTR{n_TR}_T1{round(T1 * 1000)}"
    if mode is None:
        return f"n{n}_single_{tail}"
    return f"n{n}_{mode}_NS{NS}_gap{round(gap * 100)}_{tail}"


def run_ext(n, mode, NS, gap, g, P, n_TR, force=False, run_dir=EXT_RUNS):
    """Run (or load if saved) one configuration; mode=None is the NS = 1 baseline.
    Returns (data, new). data['per_tr'][i] = {slice: [S, D]} for TR i+1."""
    run_dir = Path(run_dir)
    run_dir.mkdir(parents=True, exist_ok=True)
    key = ext_key(n, mode, NS, gap, n_TR, P['T1'])
    path = run_dir / f"{key}.json"
    if path.exists() and not force:
        return json.loads(path.read_text()), False
    t0 = time.perf_counter()
    r = run_multislice(1 if mode is None else NS, gap if gap else 0.2, n, mode or "sequential",
                       g, P, n_TR=n_TR)
    data = dict(key=key, n=n, mode=mode or "single", NS=1 if mode is None else NS, gap=gap,
                g=g, g180_key=g180_key(g180_settings(n, P)), n_TR=n_TR, T1=P['T1'],
                order=[int(k) for k in r["per_tr"][0]],
                per_tr=[{str(k): [S, D] for k, (S, D) in res.items()} for res in r["per_tr"]],
                params=dict(P=P, K=K, spoil=True, window="none", rephase_frac=0.5, rf="frame"),
                git=git_state(), runtime_s=round(time.perf_counter() - t0, 2),
                finished=time.strftime("%Y-%m-%d %H:%M:%S"))
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=1))
    tmp.replace(path)
    return data, True


def tr_slices(run, i):
    """{slice: (S, D)} at TR index i (0-based; -1 = last)."""
    return {int(k): tuple(v) for k, v in run["per_tr"][i].items()}


def tr_summary(run, base, i):
    """summarise() at TR i, normalised to the baseline's S0 at the same TR, plus
    s1_pct (slice 1 as % of S0) and D/D0 mean."""
    per = tr_slices(run, i)
    S0, D0 = base["per_tr"][i]["1"]
    s = summarise(per, S0)
    s["s1_pct"] = 100 * per[1][0] / S0
    s["S0"] = S0
    s["D_rel"] = sum(D for _, D in per.values()) / len(per) / D0
    return s
