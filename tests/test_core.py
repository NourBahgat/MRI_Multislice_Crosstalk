"""Checks on the core sweep results (results/core, written by experiments.core_sweep).
Tests skip when the results are missing. Run: .venv/Scripts/python.exe -m pytest -v -s tests"""
import json

import numpy as np
import pytest

from src.metrics import two_level_sd
from src.results_io import RUNS, MODES, PULSES, NS_LIST, load_paper, per_slice_arrays, run_key


def get(n, mode, NS, gap):
    path = RUNS / f"{run_key(n, mode, NS, gap)}.json"
    if not path.exists():
        pytest.skip(f"missing {path.name}: run python -m experiments.core_sweep")
    return json.loads(path.read_text())


def classes(mode, ks):
    """Boolean mask of the clean class: odd slices (interleaved) or slice 1 (sequential)."""
    return ks % 2 == 1 if mode == "interleaved" else ks == 1


# Gap 100 % (10 mm spacing): the neighbours' pulses hardly reach, so every slice
# keeps its single-slice signal.
@pytest.mark.parametrize("n", (3, 4))
@pytest.mark.parametrize("mode", MODES)
def test_gap100_clean(n, mode):
    r = get(n, mode, 13, 1.0)
    _, S, _ = per_slice_arrays(r)
    rel = S / r["S0"]
    print(f"\n  n={n} {mode}: S/S0 min {100 * rel.min():.3f} %, max {100 * rel.max():.3f} %")
    assert np.all(np.abs(rel - 1) < 0.006)


# n = 2 has the widest 180 (smallest g), so some crosstalk remains even at 100 % gap.
def test_gap100_n2_report():
    paper = load_paper()
    for mode in MODES:
        r = get(2, mode, 13, 1.0)
        _, S, _ = per_slice_arrays(r)
        pm = 100 * paper["table3_signal_NS13"]["2"][mode]["100"][0] / paper["S0"]["2"]
        print(f"\n  n=2 {mode} gap 100 %: S/S0 min {100 * S.min() / r['S0']:.2f} %, "
              f"mean {100 * S.mean() / r['S0']:.2f} % (paper mean {pm:.2f} %)", end="")
    print()


# Two-level structure (guide section 8.2): on the first pass, slices fall into a clean
# class and a damaged class, so the SD across slices follows from the class means alone.
@pytest.mark.parametrize("n", PULSES)
@pytest.mark.parametrize("mode", MODES)
def test_two_level_ours(n, mode):
    r = get(n, mode, 13, 0.2)
    ks, S, _ = per_slice_arrays(r)
    c = classes(mode, ks)
    pred = two_level_sd(S[c].mean(), S[~c].mean(), c.sum(), (~c).sum())
    actual = S.std(ddof=1)
    print(f"\n  n={n} {mode}: predicted SD {pred:.4f}, actual {actual:.4f} "
          f"({100 * (pred / actual - 1):+.2f} %)")
    assert abs(pred / actual - 1) < 0.05


# The same check on the paper's Table 1. The paper gives only mean and SD, so the
# clean class is taken as S0 and the damaged class is implied by the mean.
def test_two_level_paper():
    paper = load_paper()
    excluded = paper["excluded"]
    print("\n  paper Table 1: SD predicted from mean (clean = S0) vs reported")
    preds = []
    for n in PULSES:
        S0 = paper["S0"][str(n)]
        for mode in MODES:
            for NS in NS_LIST:
                m, sd = paper["table1_signal_gap20"][str(n)][mode][str(NS)]
                nc = (NS + 1) // 2 if mode == "interleaved" else 1
                dmg = (NS * m - nc * S0) / (NS - nc)
                pred = two_level_sd(S0, dmg, nc, NS - nc)
                preds.append(pred)
                flag = "  <- EXCLUDED (copy error)" if f"n{n}_{mode}_NS{NS}" in excluded else ""
                print(f"  n={n} {mode:>11} NS={NS:2d}: predicted {pred:6.2f}, reported {sd:6.2f} "
                      f"({100 * (pred / sd - 1):+6.1f} %){flag}")
    assert np.all(np.isfinite(preds))
    assert "n4_sequential_NS5" in excluded
