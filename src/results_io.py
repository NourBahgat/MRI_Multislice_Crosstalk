"""Reading and writing the core sweep results (results/core) and the paper's tables."""
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
CORE = ROOT / "results" / "core"
RUNS, PROFILES = CORE / "runs", CORE / "profiles"
PAPER = ROOT / "results" / "paper_tables.json"
NS_LIST, MODES, PULSES = (3, 5, 7, 13), ("interleaved", "sequential"), (2, 3, 4)


def run_key(n, mode=None, NS=None, gap=None):
    """'n3_single' for the single-slice baseline, else e.g. 'n3_interleaved_NS13_gap20'."""
    if mode is None:
        return f"n{n}_single"
    return f"n{n}_{mode}_NS{NS}_gap{round(gap * 100)}"


def load_run(key):
    return json.loads((RUNS / f"{key}.json").read_text())


def load_all_runs():
    """{key: run dict} for every saved run."""
    return {p.stem: json.loads(p.read_text()) for p in sorted(RUNS.glob("*.json"))}


def load_profiles(key):
    """dict(z, ks, centres, profiles[NS x Nz]) saved for NS = 13 runs and baselines."""
    with np.load(PROFILES / f"{key}.npz") as f:
        return {k: f[k] for k in f.files}


def load_paper():
    return json.loads(PAPER.read_text())


def per_slice_arrays(run):
    """(ks, S, D) arrays in slice-number order."""
    ks = sorted(int(k) for k in run["per_slice"])
    S = np.array([run["per_slice"][str(k)]["S"] for k in ks])
    D = np.array([run["per_slice"][str(k)]["D"] for k in ks])
    return np.array(ks), S, D
