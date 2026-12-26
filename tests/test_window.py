"""Hamming window option (sinc_pulse window='hamming' and the window switch in the sequence).
The default 'none' must reproduce the saved results.
Run: .venv/Scripts/python.exe -m pytest -v -s tests/test_window.py"""
import json

import numpy as np
import pytest

from src.bloch import P, apply_rf
from src.pulses import sinc_pulse
from src.results_io import RUNS, run_key
from src.sequence import Z_GRID as z, equilibrium, excite, load_g_opt, run_multislice, spin_echo

NS = (2, 3, 4)


# 1. Shape: symmetric, 1 at the centre, 0.08 of the plain sinc at the ends, same duration.
@pytest.mark.parametrize("n", NS)
def test_envelope(n):
    t, a = sinc_pulse(n, P['tau'], P['dt'], "hamming")
    t0, a0 = sinc_pulse(n, P['tau'], P['dt'])
    assert np.array_equal(t, t0) and np.allclose(a, a[::-1], atol=1e-12)
    w = a / a0
    assert abs(w[len(w) // 2] - 1) < 1e-4 and abs(w[0] - 0.08) < 1e-4


def test_unknown_window():
    with pytest.raises(ValueError):
        sinc_pulse(3, P['tau'], P['dt'], "typo")


# 2. The flip angle is still exact on resonance (B1 is rescaled to the new envelope).
@pytest.mark.parametrize("n", NS)
def test_flip_angle(n):
    Pn = dict(P, T1=1e12, T2=1e12)
    shape = sinc_pulse(n, P['tau'], P['dt'], "hamming")
    Mz = [apply_rf(equilibrium(1, P), np.zeros(1), shape, f, 90, 0.0, 0.0, Pn)[2, 0] for f in (90, 180)]
    assert abs(Mz[0]) < 1e-9 and abs(Mz[1] + 1) < 1e-9


# 3. The point of the window: far from the slice (> 7.5 mm) the 90's sidelobes drop a lot.
@pytest.mark.parametrize("n", NS)
def test_far_sidelobes(n):
    far = np.abs(z) > 7.5e-3
    side = {}
    for w in ("none", "hamming"):
        M = excite(equilibrium(z.size, P), z, n, 0.0, P, window=w)
        side[w] = np.hypot(M[0], M[1])[far].max()
    print(f"\n  n={n}: far sidelobe {side['none']:.4f} -> {side['hamming']:.4f}")
    assert side["hamming"] < 0.5 * side["none"]


# 4. window='none' is the old behaviour (saved core run).
def test_none_reproduces_saved_run():
    path = RUNS / f"{run_key(3, 'interleaved', 3, 0.2)}.json"
    if not path.exists():
        pytest.skip(f"missing {path.name}: run python -m experiments.core_sweep")
    saved = json.loads(path.read_text())["per_slice"]
    res = run_multislice(3, 0.2, 3, "interleaved", load_g_opt(3, P), P, window="none")["per_tr"][0]
    for k, (S, D) in res.items():
        assert abs(S / saved[str(k)]["S"] - 1) < 1e-9 and abs(D / saved[str(k)]["D"] - 1) < 1e-9


# 5. window180 sets the window of the 180 only.
def test_window180_same_as_both():
    M = equilibrium(z.size, P)
    a = spin_echo(M, z, 3, 0.0, 0.6, P, 1, window="hamming")
    b = spin_echo(M, z, 3, 0.0, 0.6, P, 1, window="hamming", window180="hamming")
    assert all(np.array_equal(x, y) for x, y in zip(a, b))


def test_window180_leaves_the_90_alone():
    # With the 180 not played, window180 must have no effect; with it played, it must.
    M = equilibrium(z.size, P)
    off = [spin_echo(M, z, 3, 0.0, 0.6, P, 1, play_180=False, window180=w)[0] for w in (None, "hamming")]
    on = [spin_echo(M, z, 3, 0.0, 0.6, P, 1, window180=w)[0] for w in (None, "hamming")]
    assert np.array_equal(*off) and not np.allclose(*on)
