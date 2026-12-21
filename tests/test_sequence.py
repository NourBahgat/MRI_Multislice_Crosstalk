"""Tests for src/sequence.py (single-slice spin echo). Run: .venv/Scripts/python.exe -m pytest -v -s tests"""
from functools import lru_cache

import numpy as np
import pytest

from src.bloch import P
from src.metrics import slice_metrics
from src.sequence import (Z_GRID as z, equilibrium, optimise_g180, spin_echo,
                          tile_grid, voxel_avg, load_g_opt)

NS = (2, 3, 4)
I0 = int(np.argmin(np.abs(z)))          # index of z = 0


@lru_cache(maxsize=None)
def opt(n):
    """(g_opt, gs, echo FWHMs, f90). Cached because the g scan is the slow part."""
    return optimise_g180(n, P)


def g_opt(n):
    """g_opt from results/g180.json (made by experiments.stage4_single_slice)."""
    return load_g_opt(n, P)


@lru_cache(maxsize=None)
def echo(n, g, K=4, zk=0.0):
    """Voxel-averaged echo magnetisation (3 x Nz)."""
    zt = tile_grid(z, K)
    Me, _ = spin_echo(equilibrium(zt.size, P), zt, n, zk, g, P, K)
    return voxel_avg(Me, K)


# 1. At the slice centre both pulses are exact, so the echo has the full spin-echo
#    amplitude exp(-TE/T2). Off-resonance and gradient phase are refocused.
@pytest.mark.parametrize("n", NS)
def test_echo_amplitude(n):
    Me = echo(n, g_opt(n))
    m0, ref = np.hypot(Me[0, I0], Me[1, I0]), np.exp(-P['TE'] / P['T2'])
    print(f"\n  n={n}: |Mxy(0)| = {m0:.5f}, exp(-TE/T2) = {ref:.5f}, "
          f"err = {100 * (m0 / ref - 1):+.3f} %")
    assert abs(m0 / ref - 1) < 0.005


# 2. 90 about y puts M on -x, and a 180 about x leaves the x axis unchanged,
#    so the echo at the centre lies on the x axis.
@pytest.mark.parametrize("n", NS)
def test_echo_phase(n):
    Me = echo(n, g_opt(n))
    ph = np.degrees(np.arctan2(Me[1, I0], abs(Me[0, I0])))
    print(f"\n  n={n}: echo phase at z=0 = {ph:+.2e} deg")
    assert abs(ph) < 1.0


# 3. With g = 1 the 180 refocuses a narrower band than the 90 excited.
@pytest.mark.parametrize("n", NS)
def test_g1_narrows_echo(n):
    _, gs, fws, f90 = opt(n)
    fw1 = fws[np.argmin(np.abs(gs - 1.0))]
    print(f"\n  n={n}: f90 = {f90 * 1e3:.3f} mm, echo FWHM at g=1 = {fw1 * 1e3:.3f} mm")
    assert fw1 < 0.9 * f90


# 4. Optimised 180 gradient scale. The fresh scan must also match the cached
#    value in results/g180.json that the other tests and later stages use.
@pytest.mark.parametrize("n, expected", [(2, 0.425), (3, 0.675), (4, 0.725)])
def test_g_opt(n, expected):
    g = opt(n)[0]
    print(f"\n  n={n}: g_opt = {g:.3f} (expected {expected}, cached {g_opt(n):.3f})")
    assert abs(g - expected) <= 0.05 + 1e-9
    assert g == g_opt(n)


# 5. Without crushers (K = 1), the FID made by the imperfect 180 at the slice
#    edges adds to the echo with the wrong phase and raises the phase dispersion D.
@pytest.mark.parametrize("n", NS)
def test_crushers(n):
    g = g_opt(n)
    D = {K: slice_metrics(echo(n, g, K), z, 0.0, P['thk'])[1] for K in (1, 4)}
    print(f"\n  n={n}: D0(K=1) = {D[1]:.3f} deg, D0(K=4) = {D[4]:.3f} deg")
    assert D[4] < D[1]


# 6. Moving the slice (by RF frequency offset) does not change its signal.
@pytest.mark.parametrize("n", NS)
def test_offset_slice_signal(n):
    g = g_opt(n)
    S0 = slice_metrics(echo(n, g), z, 0.0, P['thk'])[0]
    S10 = slice_metrics(echo(n, g, zk=10e-3), z, 10e-3, P['thk'])[0]
    print(f"\n  n={n}: S(zk=0) = {S0:.4f}, S(zk=+10 mm) = {S10:.4f}, "
          f"diff = {100 * (S10 / S0 - 1):+.4f} %")
    assert abs(S10 / S0 - 1) < 0.001
