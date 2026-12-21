"""Tests for src/bloch.py. Run: .venv/Scripts/python.exe -m pytest -v -s tests"""
import numpy as np
from scipy.linalg import expm

from src.bloch import GAMMA, P, rotate, relax, grad_lobe

rng = np.random.default_rng(0)


def random_fields(N, bmin=2 * np.pi * 500, bmax=2 * np.pi * 2000):
    """Random field directions (tilted, not just along z), |b| in [bmin, bmax] rad/s."""
    d = rng.normal(size=(3, N))
    d /= np.linalg.norm(d, axis=0)
    return d * rng.uniform(bmin, bmax, N)


def bloch_expm(M, b, t, T1, T2, M0):
    """Reference solution: dM/dt = A M + c (Eq. 2.9), c = (0, 0, M0/T1).
    Augment to 4 x 4, [M; 1]' = [[A, c], [0, 0]] [M; 1], then use the matrix exponential."""
    bx, by, bz = b
    A = np.zeros((4, 4))
    A[:3, :3] = [[-1 / T2, bz, -by],
                 [-bz, -1 / T2, bx],
                 [by, -bx, -1 / T1]]
    A[2, 3] = M0 / T1
    return (expm(A * t) @ np.append(M, 1.0))[:3]


# 1. Rotation is norm-preserving: |M| must not drift over many steps.
def test_norm_conserved():
    N = 50
    M = rng.normal(size=(3, N))
    M /= np.linalg.norm(M, axis=0)
    for _ in range(10_000):
        b = random_fields(N)
        M = rotate(M, b[0], b[1], b[2], rng.uniform(0, 1e-3))
    assert np.max(np.abs(np.linalg.norm(M, axis=0) - 1)) < 1e-12


# 2. Left-handed convention: 90 deg about +y takes +z to -x.
def test_90y_sign():
    M = np.array([[0.0], [0.0], [1.0]])
    out = rotate(M, 0.0, np.pi / 2, 0.0, 1.0)
    assert np.allclose(out[:, 0], [-1, 0, 0], atol=1e-12, rtol=0)


# 3a. Without relaxation, rotate must match the matrix exponential exactly.
def test_rotate_vs_expm_no_relax():
    N, t = 100, 1e-3
    b, M = random_fields(N), rng.normal(size=(3, N))
    out = rotate(M, b[0], b[1], b[2], t)
    ref = np.stack([bloch_expm(M[:, i], b[:, i], t, 1e12, 1e12, 1.0) for i in range(N)], 1)
    assert np.max(np.abs(out - ref)) < 1e-12


# 3b. With relaxation, rotate-then-relax is operator splitting. The error comes
# from rotation and relaxation not commuting, and is first order: halving dt halves it.
def test_rotate_relax_vs_expm_first_order():
    N, t, T1, T2, M0 = 100, 1e-3, P['T1'], 10e-3, P['M0']
    Pr = dict(T1=T1, T2=T2, M0=M0)
    b = random_fields(N)
    M0v = np.zeros((3, N)); M0v[2] = 1.0
    ref = np.stack([bloch_expm(M0v[:, i], b[:, i], t, T1, T2, M0) for i in range(N)], 1)
    errs = []
    for dt in (20e-6, 10e-6, 5e-6):
        M = M0v.copy()
        for _ in range(int(round(t / dt))):
            M = relax(rotate(M, b[0], b[1], b[2], dt), dt, Pr)
        errs.append(np.max(np.abs(M - ref)))
        print(f"\n  dt = {dt * 1e6:4.0f} us: max error = {errs[-1]:.3e}", end="")
    ratios = [errs[i] / errs[i + 1] for i in range(2)]
    print(f"\n  ratios: {ratios[0]:.3f}, {ratios[1]:.3f}")
    assert all(1.7 < r < 2.3 for r in ratios)


# 4. Exact relaxation composes: 1000 steps of 1 ms equal one step of 1 s.
def test_relax_composes():
    M = rng.normal(size=(3, 20))
    Ms = M.copy()
    for _ in range(1000):
        Ms = relax(Ms, 1e-3, P)
    assert np.max(np.abs(Ms - relax(M, 1.0, P))) < 1e-12


# 5. A gradient lobe gives a linear phase ramp across z: phi(z) = -GAMMA*area*z.
def test_grad_lobe_phase():
    z = np.linspace(-0.075, 0.075, 1001)
    area = 1e-5                                    # T*s/m, ~200 rad at the edges
    M = np.zeros((3, z.size)); M[0] = 1.0; M[2] = 0.3
    out = grad_lobe(M, z, area)
    diff = np.angle(np.exp(1j * (np.arctan2(out[1], out[0]) + GAMMA * area * z)))
    assert np.max(np.abs(diff)) < 1e-10
    assert np.max(np.abs(out[2] - M[2])) < 1e-15


# 6. On-resonance hard pulse: a constant B1 along +y for Tp with gamma*B1*Tp = pi/2
# is a 90 deg pulse, whether applied in one step or in 1000 small ones.
def test_b1_pulse():
    Tp, n = 1e-3, 1000
    B1 = (np.pi / 2) / (GAMMA * Tp)
    print(f"\n  B1 = {B1 * 1e6:.3f} uT")
    M = np.array([[0.0], [0.0], [1.0]])
    Ms = M.copy()
    for _ in range(n):
        Ms = rotate(Ms, 0.0, GAMMA * B1, 0.0, Tp / n)
    assert np.max(np.abs(Ms - rotate(M, 0.0, np.pi / 2, 0.0, 1.0))) < 1e-10
    assert abs(Ms[2, 0]) < 1e-10
    assert abs(B1 * 1e6 - 5.87) < 0.01
