"""RF pulse shapes and slice-select gradient (SI units)."""
import numpy as np

GBAR = 42.577e6                       # gamma / (2 pi), Hz/T
WINDOWS = ("none", "hamming")


def sinc_pulse(n, tau, dt, window="none"):
    """Sinc envelope with n zero crossings on each side of the centre, lobe width tau.
    Its Fourier transform is close to a rect of width 1/tau Hz, so in the small-tip
    regime it excites a nearly rectangular band of frequencies. Duration Tp = 2*n*tau.
    Samples sit at interval midpoints: t_j = (j + 0.5)*dt - Tp/2.
    window: 'none' cuts the sinc off abruptly at +-Tp/2. 'hamming' multiplies it by
    0.54 + 0.46*cos(2*pi*t/Tp), which goes smoothly from 1 at the centre to 0.08 at the
    ends: lower sidelobes, but wider transition bands (slice edges)."""
    if window not in WINDOWS:
        raise ValueError(f"window {window!r}, expected one of {WINDOWS}")
    Tp = 2 * n * tau
    t = (np.arange(int(round(Tp / dt))) + 0.5) * dt - Tp / 2
    a = np.sinc(t / tau)              # np.sinc(x) = sin(pi x) / (pi x)
    if window == "hamming":
        a = a * (0.54 + 0.46 * np.cos(2 * np.pi * t / Tp))
    return t, a


def g90(P):
    """Slice-select gradient (T/m). Under G, frequency maps to position as
    f = GBAR*G*z. A bandwidth of 1/tau Hz then covers thickness thk when G = (1/tau)/(GBAR*thk)."""
    return (1 / P['tau']) / (GBAR * P['thk'])


def small_tip_profile(shape, flip_deg, G, z, dt, M0=1.0):
    """Small-tip approximation: |Mxy(z)| ~ M0 * |sum_j gamma*B1_j exp(-i GAMMA G z t_j)| * dt.
    This is the Fourier transform of the RF envelope, evaluated at spatial frequency
    GAMMA*G*z (direct sum, not FFT). It is valid while sin(flip) ~ flip."""
    from src.bloch import GAMMA
    t, a = shape
    gB1 = np.deg2rad(flip_deg) / (np.sum(a) * dt) * a
    ph = np.exp(-1j * GAMMA * G * np.outer(np.asarray(z, float), t))
    return M0 * np.abs(ph @ gB1) * dt
