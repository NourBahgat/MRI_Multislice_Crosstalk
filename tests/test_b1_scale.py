"""b1_scale switch (transmit-field error): b1_scale = 1 must reproduce the saved results
bit for bit; a 10 % error either way must lower the single-slice signal.
Run: .venv/Scripts/python.exe -m pytest -v -s tests/test_b1_scale.py"""
import json

import numpy as np
import pytest

from src.bloch import P
from src.results_io import RUNS, run_key
from src.sequence import load_g_opt, run_multislice


def saved(key):
    path = RUNS / f"{key}.json"
    if not path.exists():
        pytest.skip(f"missing {path.name}: run python -m experiments.core_sweep")
    return json.loads(path.read_text())


@pytest.mark.parametrize("n", (2, 3))
def test_b1_one_reproduces_single_slice(n):
    r = saved(run_key(n))
    S, D = run_multislice(1, 0.2, n, "sequential", load_g_opt(n, P), P, b1_scale=1.0)["per_tr"][0][1]
    print(f"n={n}: S {S!r} vs saved {r['S0']!r}")
    assert S == r["S0"] and D == r["D0"]


@pytest.mark.parametrize("mode", ("sequential", "interleaved"))
def test_b1_one_reproduces_multislice(mode):
    r = saved(run_key(2, mode, 3, 0.2))
    res = run_multislice(3, 0.2, 2, mode, load_g_opt(2, P), P, b1_scale=1.0)["per_tr"][0]
    for k, (S, D) in res.items():
        assert S == r["per_slice"][str(k)]["S"] and D == r["per_slice"][str(k)]["D"]


def test_b1_error_lowers_signal():
    # The 90 and the 180 are both off by the same factor: on resonance the echo goes as
    # sin(b*90) * sin^2(b*90), which is maximal at b = 1 and about 0.964 at b = 0.9 or 1.1.
    g = load_g_opt(3, P)
    S = {b: run_multislice(1, 0.2, 3, "sequential", g, P, b1_scale=b)["per_tr"][0][1][0]
         for b in (0.9, 1.0, 1.1)}
    ideal = np.sin(np.deg2rad(81)) ** 3
    print({b: f"{S[b] / S[1.0]:.4f}" for b in S}, f"centre-isochromat estimate {ideal:.4f}")
    assert S[0.9] < S[1.0] and S[1.1] < S[1.0]
    assert 0.9 < S[0.9] / S[1.0] < 1.0 and 0.9 < S[1.1] / S[1.0] < 1.0
