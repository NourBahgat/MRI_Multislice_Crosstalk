"""Core Bloch-equation operators (SI units: s, T, m, rad).

Convention: dM/dt = M x b with b = gamma*B (rad/s), gamma > 0. Spins precess
clockwise (left-handed) about b.
"""
import numpy as np

GAMMA = 2 * np.pi * 42.577e6          # proton gyromagnetic ratio, rad/s/T

# Default parameters (paper values).
P = dict(T1=0.809, T2=0.101, M0=1.0,  # relaxation (s), equilibrium magnetisation
         TE=0.018, TR=0.455, TRmin=0.035,  # echo time, repetition times (s)
         thk=5e-3,                    # slice thickness (m)
         tau=0.75e-3,                 # RF pulse duration (s)
         dt=5e-6)                     # simulation time step (s)


def rotate(M, bx, by, bz, dt):
    """Exact solution of dM/dt = M x b over dt, for b constant during dt.
    The motion is a rotation about n = b/|b| by th = |b| dt, in the left-handed sense:
        M' = M cos th - (n x M) sin th + n (n.M)(1 - cos th).
    M is 3 x N. bx, by, bz may be scalars or length-N arrays (one field per isochromat)."""
    N = M.shape[1]
    b = np.empty((3, N))
    b[0], b[1], b[2] = bx, by, bz     # broadcast scalars to all isochromats
    bmag = np.sqrt(np.sum(b * b, axis=0))
    # Zero field means no rotation: set n = 0 (not 0/0), so th = 0 and M' = M.
    n = np.divide(b, bmag, out=np.zeros_like(b), where=bmag > 0)
    th = bmag * dt
    c, s = np.cos(th), np.sin(th)
    return M * c - np.cross(n, M, axis=0) * s + n * np.sum(n * M, axis=0) * (1 - c)


def relax(M, t, P):
    """Exact relaxation over duration t (no fields): the transverse part decays
    with T2, and Mz recovers toward M0 with T1."""
    E1, E2 = np.exp(-t / P['T1']), np.exp(-t / P['T2'])
    out = M.copy()
    out[0:2] *= E2
    out[2] = M[2] * E1 + P['M0'] * (1 - E1)
    return out


def grad_lobe(M, z, area):
    """Gradient lobe with area = integral of G dt (T*s/m), applied to spins at
    positions z (m). It adds field Bz = G z, so each spin precesses about +z and
    gets transverse phase phi = -GAMMA*area*z (the minus sign comes from the
    left-handed convention). Mz is unchanged."""
    return rotate(M, 0.0, 0.0, GAMMA * area * np.asarray(z, float), 1.0)


_AXES = {"x": (1.0, 0.0, 0.0), "y": (0.0, 1.0, 0.0), "z": (0.0, 0.0, 1.0)}


def hard_pulse(M, axis, angle_deg):
    """Instantaneous (hard) pulse: rotate by angle_deg about axis ('x', 'y', 'z'
    or a 3-vector). Only |b|*dt sets the flip angle, so this applies b = angle for 1 s."""
    n = np.asarray(_AXES[axis] if isinstance(axis, str) else axis, float)
    b = n / np.linalg.norm(n) * np.deg2rad(angle_deg)
    return rotate(M, b[0], b[1], b[2], 1.0)


def apply_rf(M, z, shape, flip_deg, phase_deg, G, zk, P):
    """Shaped RF pulse played with slice-select gradient G (T/m), at spin positions z (m).
    shape = (t, a) from pulses.sinc_pulse, sampled with step P['dt'].
    - Amplitude: a small-angle rotation adds gamma*B1*dt, so the on-resonance flip
      angle is gammaB1max * sum(a) * dt. Solve for gammaB1max.
    - Slice position: a spin at z precesses at -GAMMA*G*z (left-handed). Modulating
      the B1 phase at wk = -GAMMA*G*zk keeps B1 on resonance at zk, which moves the slice there.
    - phase_deg sets the B1 axis in the transverse plane (0 = +x, 90 = +y).
    Each step uses the exact rotation about (b1x, b1y, GAMMA*G*z), then exact relaxation."""
    t, a = shape
    dt = P['dt']
    gB1max = np.deg2rad(flip_deg) / (np.sum(a) * dt)
    wk = -GAMMA * G * zk
    b1 = gB1max * a * np.exp(1j * (wk * t + np.deg2rad(phase_deg)))
    bz = GAMMA * G * np.asarray(z, float)
    for j in range(len(t)):
        M = rotate(M, b1[j].real, b1[j].imag, bz, dt)
        M = relax(M, dt, P)
    return M
