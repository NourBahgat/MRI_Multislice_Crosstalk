"""apply_rf method='frame' (exact slice offset) vs method='modulated'.
Run: .venv/Scripts/python.exe -m pytest -v -s tests"""
import numpy as np
import pytest

from src.bloch import P, apply_rf
from src.metrics import slice_metrics
from src.pulses import sinc_pulse, g90
from src.sequence import equilibrium, load_g_opt, spin_echo, tile_grid, voxel_avg


# 'frame' at the default dt must agree with a converged 'modulated' reference for any
# offset: the frame method removes the offset-dependent discretisation error.
# The reference uses dt = 0.25 us: at 60 mm, 'modulated' at 1 us is itself still
# off by 6.6e-4 (its error falls ~4x per halving of dt: 6.6e-4, 1.6e-4, 3.8e-5 at
# 1, 0.5, 0.25 us), i.e. the 5 us frame result is more accurate than 1 us modulated.
@pytest.mark.parametrize("n", (2, 3, 4))
@pytest.mark.parametrize("zk", (0.0, 0.030, 0.060))
def test_frame_matches_fine_modulated(n, zk):
    z = zk + np.arange(-60, 61) * 0.25e-3                   # +-15 mm around the slice
    worst = 0.0
    for flip, phase, G in ((90, 90, g90(P)), (180, 0, load_g_opt(n, P) * g90(P))):
        Pf = dict(P, dt=0.25e-6)
        Mf = apply_rf(equilibrium(z.size, P), z, sinc_pulse(n, P['tau'], P['dt']), flip, phase, G, zk, P)
        Mm = apply_rf(equilibrium(z.size, Pf), z, sinc_pulse(n, P['tau'], Pf['dt']), flip, phase, G, zk, Pf,
                      method="modulated")
        worst = max(worst, np.abs(Mf - Mm).max())
    print(f"\n  n={n} zk={zk * 1e3:.0f} mm: max |frame(5 us) - modulated(0.25 us)| = {worst:.2e}")
    assert worst < 2e-4


# A slice 60 mm off centre now has the same signal as the centre slice.
@pytest.mark.parametrize("n", (2, 3, 4))
def test_offset_slice_signal_exact(n):
    base, K = np.arange(-400, 401) * 0.05e-3, 4
    g = load_g_opt(n, P)
    S = {}
    for zk in (0.0, 0.060):
        z = base + zk
        zt = tile_grid(z, K)
        Me = voxel_avg(spin_echo(equilibrium(zt.size, P), zt, n, zk, g, P, K)[0], K)
        S[zk] = slice_metrics(Me, z, zk, P['thk'])[0]
    r = S[0.060] / S[0.0]
    print(f"\n  n={n}: S(60 mm)/S(0) = {100 * r:.4f} %")
    assert abs(r - 1) < 2e-4
