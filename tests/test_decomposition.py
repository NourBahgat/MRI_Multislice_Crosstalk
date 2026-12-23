"""Switches for the 90/180 crosstalk decomposition: play_90/play_180 in spin_echo and
neighbour_mode in run_multislice. Defaults (both pulses played, 'full') must reproduce
the saved results exactly. Run: .venv/Scripts/python.exe -m pytest -v -s tests/test_decomposition.py"""
import json

import numpy as np
import pytest

from src.bloch import P, apply_rf
from src.pulses import g90, sinc_pulse
from src.results_io import RUNS, run_key
from src.sequence import (K, Z_GRID, equilibrium, load_g_opt, run_multislice, skip_rf,
                          spin_echo, tile_grid)


def saved(key):
    path = RUNS / f"{key}.json"
    if not path.exists():
        pytest.skip(f"missing {path.name}: run python -m experiments.core_sweep")
    return json.loads(path.read_text())


def test_both_played_reproduces_spin_echo():
    zt = tile_grid(Z_GRID, K)
    M = equilibrium(zt.size, P)
    a = spin_echo(M, zt, 3, 2e-3, 0.7, P, K)
    b = spin_echo(M, zt, 3, 2e-3, 0.7, P, K, play_90=True, play_180=True)
    assert all(np.array_equal(x, y) for x, y in zip(a, b))


@pytest.mark.parametrize("mode", ("sequential", "interleaved"))
def test_full_mode_reproduces_saved_run(mode):
    r = saved(run_key(2, mode, 3, 0.2))
    res = run_multislice(3, 0.2, 2, mode, load_g_opt(2, P), P,
                         neighbour_mode="full", target=2)["per_tr"][0]
    for k, (S, D) in res.items():
        assert S == r["per_slice"][str(k)]["S"] and D == r["per_slice"][str(k)]["D"]


def test_skip_rf_equals_zero_flip():
    # A skipped pulse = gradient + relaxation, same as playing the pulse with flip 0.
    z = np.linspace(-0.02, 0.02, 201)
    M = np.vstack([0.3 * np.ones_like(z), 0.2 * np.ones_like(z), 0.5 * np.ones_like(z)])
    n, G = 3, 0.7 * g90(P)
    shape = sinc_pulse(n, P['tau'], P['dt'])
    a = apply_rf(M, z, shape, 0.0, 0, G, 6e-3, P)
    b = skip_rf(M, z, G, 2 * n * P['tau'], P)
    print(f"max |difference| = {np.abs(a - b).max():.2e}")
    assert np.abs(a - b).max() < 1e-9


def test_first_target_same_in_all_modes():
    # The target is played first (sequential slice 1): no earlier neighbour has acted on it,
    # so its signal is the same in all modes.
    g = load_g_opt(2, P)
    S = {m: run_multislice(3, 0.2, 2, "sequential", g, P, neighbour_mode=m, target=1)["per_tr"][0][1][0]
         for m in ("full", "90only", "180only")}
    assert S["full"] == S["90only"] == S["180only"]
