"""Tests for run_multislice (n = 3, g from results/g180.json).
Run: .venv/Scripts/python.exe -m pytest -v -s tests"""
from functools import lru_cache

import numpy as np

from src.bloch import P
from src.metrics import slice_metrics
from src.sequence import (Z_GRID, equilibrium, load_g_opt, run_multislice,
                          spin_echo, tile_grid, voxel_avg)

N = 3
G = load_g_opt(N, P)


@lru_cache(maxsize=None)
def S0():
    """Stage 4 single-slice signal (+-20 mm grid, slice at 0)."""
    zt = tile_grid(Z_GRID, 4)
    Me = voxel_avg(spin_echo(equilibrium(zt.size, P), zt, N, 0.0, G, P, 4)[0], 4)
    return slice_metrics(Me, Z_GRID, 0.0, P['thk'])[0]


@lru_cache(maxsize=None)
def run(NS, gap, reset=False):
    return run_multislice(NS, gap, N, "sequential", G, P, reset_each_slice=reset)


def ratios(r):
    return {k: S / S0() for k, (S, D) in r["per_tr"][0].items()}


def show(rs):
    return ", ".join(f"{k}: {v:.5f}" for k, v in rs.items())


# 1. One slice on the large grid reproduces stage 4: each position evolves on its
#    own, so the extra grid points change nothing.
def test_single_slice_matches_stage4():
    S = run(1, 0.2)["per_tr"][0][1][0]
    print(f"\n  NS=1: S = {S:.10f}, stage 4 S0 = {S0():.10f}")
    assert abs(S / S0() - 1) < 1e-10


# 2. 100 % gap (10 mm spacing): the neighbours' pulses barely reach, so no crosstalk.
def test_wide_gap_no_crosstalk():
    rs = ratios(run(5, 1.0))
    print(f"\n  gap 100 %, S/S0: {show(rs)}")
    assert all(abs(v - 1) < 0.005 for v in rs.values())


# 3. 20 % gap: slice 1 goes first on fresh magnetisation. Slices 2 and 3 each follow
#    a neighbour excited one TRmin earlier, so their Mz is partly saturated.
def test_narrow_gap_crosstalk():
    rs = ratios(run(3, 0.2))
    print(f"\n  gap 20 %, S/S0: {show(rs)}")
    assert abs(rs[1] - 1) < 0.001
    assert abs(rs[2] / rs[3] - 1) < 0.001
    assert rs[2] < 0.99 and rs[3] < 0.99


# 4. The same with the magnetisation reset after each slot: the loss disappears,
#    so it comes from the shared state (crosstalk), not from the slice positions.
def test_reset_removes_crosstalk():
    rs = ratios(run(3, 0.2, reset=True))
    print(f"\n  gap 20 %, reset each slice, S/S0: {show(rs)}")
    assert all(abs(v - 1) < 0.001 for v in rs.values())


# 5. The ideal spoiler leaves no transverse magnetisation anywhere.
def test_spoiler():
    M = run(1, 0.2)["M"]
    mxy = np.max(np.hypot(M[0], M[1]))
    print(f"\n  max |Mxy| after spoiled slot = {mxy}")
    assert mxy == 0.0
