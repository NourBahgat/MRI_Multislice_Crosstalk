"""Tests for src/pulses.py and bloch.apply_rf. Run: .venv/Scripts/python.exe -m pytest -v -s tests"""
import numpy as np
import pytest

from src.bloch import GAMMA, P, apply_rf, grad_lobe
from src.pulses import sinc_pulse, g90, small_tip_profile
from src.metrics import fwhm_edges

NS = (2, 3, 4)
P_NORELAX = dict(P, T1=1e12, T2=1e12)


def equilibrium(N):
    M = np.zeros((3, N)); M[2] = P['M0']
    return M


def slice_profile(n, flip, z, zk=0.0, Pr=P):
    """Excite with G90 and the sinc pulse, then rephase with a lobe of area -G*Tp/2.
    Spins at different z accumulate phase -GAMMA*G*z*t during the pulse. To first
    order the rotation acts at the pulse centre, so a lobe of half the pulse's
    gradient area, with opposite sign, undoes that phase."""
    shape = sinc_pulse(n, Pr['tau'], Pr['dt'])
    G, Tp = g90(Pr), 2 * n * Pr['tau']
    M = apply_rf(equilibrium(z.size), z, shape, flip, 90, G, zk, Pr)
    return grad_lobe(M, z, -G * Tp / 2), shape, G


# 1. Flip-angle calibration with G = 0: every sample rotates about the same axis,
#    so the angles add up exactly to the requested flip.
@pytest.mark.parametrize("n", NS)
def test_calibration(n):
    z = np.zeros(1)
    shape = sinc_pulse(n, P['tau'], P['dt'])
    M90 = apply_rf(equilibrium(1), z, shape, 90, 90, 0.0, 0.0, P_NORELAX)
    assert abs(M90[2, 0]) < 1e-9
    assert abs(np.hypot(M90[0, 0], M90[1, 0]) - 1) < 1e-9
    assert M90[0, 0] < 0                               # +z -> -x (left-handed, B1 on +y)
    M180 = apply_rf(equilibrium(1), z, shape, 180, 90, 0.0, 0.0, P_NORELAX)
    assert abs(M180[2, 0] + 1) < 1e-9
    # With relaxation during the 3-6 ms pulse, Mz is slightly off.
    r90 = apply_rf(equilibrium(1), z, shape, 90, 90, 0.0, 0.0, P)[2, 0]
    r180 = apply_rf(equilibrium(1), z, shape, 180, 90, 0.0, 0.0, P)[2, 0]
    print(f"\n  n={n} with relaxation: Mz after 90 = {r90:+.3e}, after 180 = {r180:+.6f}")


# 2. Peak B1 = flip / (GAMMA * integral of a dt), with integral = tau*(2/pi)*Si(n*pi).
@pytest.mark.parametrize("n, expected", [(2, 8.67), (3, 7.34), (4, 8.24)])
def test_peak_b1(n, expected):
    t, a = sinc_pulse(n, P['tau'], P['dt'])
    B1 = np.deg2rad(90) / (np.sum(a) * P['dt']) / GAMMA * 1e6
    print(f"\n  n={n}: peak B1 (90 deg) = {B1:.3f} uT")
    assert abs(B1 - expected) < 0.02


# 3. Small-tip: the slice profile is close to the Fourier transform of the RF envelope.
#    The small-tip formula has no T2 term, so the assert runs with relaxation off.
#    With relaxation on, T2 decay during the 3-6 ms pulse adds a further 1.5-3 % (printed only).
@pytest.mark.parametrize("n", NS)
def test_small_tip(n):
    z = np.arange(-15e-3, 15e-3 + 1e-9, 0.05e-3)
    rels = {}
    for name, Pr in (("relax off", P_NORELAX), ("relax on", P)):
        M, shape, G = slice_profile(n, 10, z, Pr=Pr)
        pred = small_tip_profile(shape, 10, G, z, P['dt'], P['M0'])
        rels[name] = np.max(np.abs(np.hypot(M[0], M[1]) - pred)) / pred.max()
    print(f"\n  n={n}: max |sim - small-tip| = {100 * rels['relax off']:.3f} % of peak "
          f"(relax on: {100 * rels['relax on']:.3f} %)")
    assert rels['relax off'] < 0.03


# 4. 90-deg slice thickness: FWHM of |Mxy| should be close to the nominal 5 mm.
def test_fwhm():
    z = np.arange(-15e-3, 15e-3 + 1e-9, 0.05e-3)
    widths = []
    for n in NS:
        M, _, _ = slice_profile(n, 90, z)
        zl, zr = fwhm_edges(z, np.hypot(M[0], M[1]))
        widths.append((zr - zl) * 1e3)
    print("\n  FWHM (mm): " + ", ".join(f"n={n}: {w:.3f}" for n, w in zip(NS, widths)))
    assert all(abs(w - 5.0) < 0.2 for w in widths)


# 5. Residual phase after rephasing. The pulse is not exactly a centre-point rotation
#    at 90 deg, so some phase remains, mostly at the slice edges.
def test_phase_after_rephase():
    z = np.arange(-15e-3, 15e-3 + 1e-9, 0.05e-3)
    for n in NS:
        M, _, _ = slice_profile(n, 90, z)
        ph = np.degrees(np.arctan2(M[1], np.abs(M[0])))
        zl, zr = fwhm_edges(z, np.hypot(M[0], M[1]))
        core = np.abs(z) <= 0.4 * P['thk']
        full = (z >= zl) & (z <= zr)
        print(f"\n  n={n}: max |phase| central 80% = {np.abs(ph[core]).max():.3f} deg, "
              f"over FWHM = {np.abs(ph[full]).max():.3f} deg", end="")
        assert np.all(np.isfinite(ph))
    print()


# 6. Off-centre slice: modulating B1 at wk = -GAMMA*G*zk moves the slice to zk.
@pytest.mark.parametrize("n", NS)
def test_offset_slice(n):
    z = np.arange(-30e-3, 30e-3 + 1e-9, 0.05e-3)
    M, _, _ = slice_profile(n, 90, z, zk=20e-3)
    w = np.hypot(M[0], M[1])
    # Use a window symmetric about zk (+-10 mm). Over the full +-30 mm grid there
    # is more room on the -z side, so its sidelobes pull the centroid toward 0.
    win = np.abs(z - 20e-3) <= 10e-3 + 1e-9
    zc = np.sum(w[win] * z[win]) / np.sum(w[win])
    print(f"\n  n={n}: centroid = {zc * 1e3:.4f} mm")
    assert abs(zc - 20e-3) < 0.1e-3
