"""Run one multislice configuration and save it in the core run format (resumable)."""
import json
import subprocess
import time
from pathlib import Path

from src.metrics import REGIONS, slice_metrics
from src.sequence import K as K_DEFAULT, Z_MULTI, g180_key, g180_settings, run_multislice

ROOT = Path(__file__).resolve().parent.parent


def git_state():
    def git(*a):
        return subprocess.run(["git", *a], cwd=ROOT, capture_output=True, text=True).stdout.strip()
    return dict(commit=git("rev-parse", "HEAD"),
                dirty=bool(git("status", "--porcelain", "--untracked-files=no")))


def run_saved(run_dir, key, n, mode, NS, gap, g, P, baseline=None, force=False,
              spoil=True, K=K_DEFAULT, rephase_frac=0.5, extra=None):
    """Run (or load, if results exist and not force) one configuration.
    mode=None: the NS = 1 single-slice baseline. Otherwise baseline is the saved
    baseline dict made with the same switches. Metrics are stored for every region
    in metrics.REGIONS; S, D, S0, D0 at the top level are the 'nominal' region."""
    run_dir = Path(run_dir)
    run_dir.mkdir(parents=True, exist_ok=True)
    path = run_dir / f"{key}.json"
    if path.exists() and not force:
        return json.loads(path.read_text()), False
    t0 = time.perf_counter()
    r = run_multislice(1 if mode is None else NS, gap or 0.2, n, mode or "sequential", g, P,
                       K=K, spoil=spoil, rephase_frac=rephase_frac)
    runtime = time.perf_counter() - t0
    per = {}
    for k, Me in r["echoes"].items():
        reg = {rg: slice_metrics(Me, r["z"], r["centres"][k], P['thk'], rg) for rg in REGIONS}
        per[k] = reg
    if mode is None:
        base = {rg: per[1][rg] for rg in REGIONS}
    else:
        base = {rg: tuple(baseline["regions0"][rg]) for rg in REGIONS}
    S0, D0 = base["nominal"]
    data = dict(key=key, n=n, mode=mode or "single", NS=1 if mode is None else NS, gap=gap,
                g=g, g180_key=g180_key(g180_settings(n, P)), S0=S0, D0=D0,
                regions0={rg: list(v) for rg, v in base.items()},
                baseline_key=baseline["key"] if baseline else key,
                order=[int(k) for k in r["per_tr"][0]],
                per_slice={str(k): dict(S=v["nominal"][0], D=v["nominal"][1],
                                        S_pct=100 * v["nominal"][0] / S0,
                                        z_centre_m=r["centres"][k],
                                        regions={rg: list(x) for rg, x in v.items()})
                           for k, v in per.items()},
                params=dict(P=P, K=K, n_TR=1, spoil=spoil, window="none", rephase_frac=rephase_frac,
                            grid=dict(z_min_m=float(Z_MULTI[0]), z_max_m=float(Z_MULTI[-1]),
                                      dz_m=round(float(Z_MULTI[1] - Z_MULTI[0]), 12),
                                      nz=int(Z_MULTI.size)), **(extra or {})),
                git=git_state(), runtime_s=round(runtime, 2),
                finished=time.strftime("%Y-%m-%d %H:%M:%S"))
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=1))
    tmp.replace(path)
    return data, True
