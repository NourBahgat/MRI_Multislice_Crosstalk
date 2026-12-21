"""Stage 1: ideal hard-pulse spin echo (no gradients, no slices). SI units: s, Hz, rad."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ---------------------------------------------------------------- parameters
# Each isochromat is a small group of spins that all see the same local field,
# so it precesses at one frequency offset df relative to the rotating frame.
# A uniform spread of df (-50..+50 Hz) models field inhomogeneity (T2' effects).
N = 201
df = np.linspace(-50.0, 50.0, N)      # Hz
M0 = 1.0                              # equilibrium magnetisation
T1, T2, TE = 0.809, 0.101, 0.018      # s
dt, t_end = 50e-6, 0.030              # s
n_steps = int(round(t_end / dt))      # 600 steps
k_180 = int(round(TE / 2 / dt))       # step index of the 180 (t = 9 ms)
k_TE = int(round(TE / dt))            # step index of the echo (t = 18 ms)
t = np.arange(n_steps + 1) * dt       # time grid, t[k] = k*dt

X, Y, Z = np.eye(3)                   # unit axes


def rotate(M, n, a):
    """Left-handed rotation (gamma > 0) of every column of M (3 x N) about unit
    axis n by angle a (scalar or length-N array, one angle per isochromat):
        M' = M cos a - (n x M) sin a + n (n . M)(1 - cos a)
    This is Rodrigues' formula with the sign of the sin term flipped, which is
    the clockwise sense in which positive-gamma spins precess about B."""
    n = np.asarray(n, float).reshape(3, 1)
    c, s = np.cos(a), np.sin(a)
    n_cross_M = np.cross(n, M, axis=0)
    n_dot_M = np.sum(n * M, axis=0)
    return M * c - n_cross_M * s + n * n_dot_M * (1 - c)


# ---------------------------------------------------------------- simulation
# Start at thermal equilibrium: all magnetisation along +z.
M = np.zeros((3, N))
M[2] = M0

# Exact per-step relaxation factors (solution of the Bloch relaxation terms
# over one dt, so no time-step error from relaxation itself).
E1, E2 = np.exp(-dt / T1), np.exp(-dt / T2)
# Precession angle per step for each isochromat: phase = 2*pi*df*t.
dphi = 2 * np.pi * df * dt

S = np.zeros(n_steps + 1)
C = np.zeros(n_steps + 1)             # phase coherence, see coherence()
fan_idx = np.linspace(0, N - 1, 7).astype(int)   # 7 evenly chosen isochromats
snap_k = {0: "t = 0+ (after 90)", int(round(0.005 / dt)): "t = 5 ms",
          k_180: "t = 9 ms (just after 180)", k_TE: "t = 18 ms (echo)"}
snaps = {}
M_TE = None


def signal(M):
    # Receiver sees the vector sum of transverse magnetisation Mxy = Mx + i My.
    # Normalised by N so a fully coherent ensemble gives S = M0.
    return np.abs(np.sum(M[0] + 1j * M[1])) / N


def coherence(M):
    # C = |sum Mxy| / sum |Mxy|. Every isochromat carries the same T2 factor,
    # so it cancels: C measures only phase alignment (1 = all in phase).
    Mxy = M[0] + 1j * M[1]
    return np.abs(np.sum(Mxy)) / np.sum(np.abs(Mxy))


# t = 0: 90 deg excitation about +y tips M from +z into the transverse plane
# (with this left-handed convention +z goes to -x). All isochromats in phase.
M = rotate(M, Y, np.pi / 2)
S[0], C[0] = signal(M), coherence(M)
snaps[0] = M[:, fan_idx].copy()

for k in range(1, n_steps + 1):
    # Free precession: each isochromat rotates about +z at its own offset,
    # so they fan out (dephase) and the net transverse vector shrinks (FID).
    M = rotate(M, Z, dphi)
    # Relaxation: transverse decays with T2 (irreversible spin-spin loss);
    # longitudinal recovers toward M0 with T1.
    M[0:2] *= E2
    M[2] = M[2] * E1 + M0 * (1 - E1)
    # t = TE/2: 180 deg refocusing pulse about +x mirrors each transverse vector
    # (My -> -My), turning accumulated phase +phi into -phi. Continued precession
    # then unwinds the phase, so all isochromats realign at t = TE: the echo.
    if k == k_180:
        M = rotate(M, X, np.pi)
    S[k], C[k] = signal(M), coherence(M)
    if k in snap_k:
        snaps[k] = M[:, fan_idx].copy()
    if k == k_TE:
        M_TE = M.copy()

# ---------------------------------------------------------------- figures
fig_dir = Path(__file__).resolve().parent.parent / "figures"
fig_dir.mkdir(exist_ok=True)
t_ms = t * 1e3

# Exact analytic signal. Summing N equally spaced phasors (spacing d_f) gives a
# Dirichlet kernel |sin(N pi d_f tau) / (N sin(pi d_f tau))|. tau is the
# effective dephasing time: t before the 180, |t - TE| after it (phase reversed).
d_f = df[1] - df[0]
tau = np.where(t < TE / 2, t, np.abs(t - TE))
den = N * np.sin(np.pi * d_f * tau)
safe = np.abs(den) > 1e-12             # tau = 0: limit of the kernel is 1
dirichlet = np.ones_like(t)
dirichlet[safe] = np.abs(np.sin(N * np.pi * d_f * tau[safe]) / den[safe])
S_analytic = dirichlet * np.exp(-t / T2)

# Signal: dephasing (fast FID decay), refocusing to an echo at TE whose height
# follows the pure-T2 envelope exp(-t/T2) since inhomogeneity is reversed.
fig, ax = plt.subplots(figsize=(8, 4.5))
ax.plot(t_ms, S, label="S(t) simulated")
ax.plot(t_ms, S_analytic, "--", c="orange", label="S(t) analytic (Dirichlet)")
ax.plot(t_ms, M0 * np.exp(-t / T2), "k:", label="exp(-t/T2)")
ax.axvline(TE / 2 * 1e3, ls="--", c="gray", label="TE/2 (180)")
ax.axvline(TE * 1e3, ls="--", c="r", label="TE (echo)")
ax.set(xlabel="t (ms)", ylabel="|S| / N", title="Stage 1: ideal spin echo")
ax.legend()
fig.tight_layout()
fig.savefig(fig_dir / "stage1_signal.png", dpi=150)

# Fan: arrows of 7 isochromats in the x-y plane at four instants.
fig, axs = plt.subplots(2, 2, figsize=(8, 8))
colors = plt.cm.coolwarm(np.linspace(0, 1, len(fan_idx)))
for ax, (k, title) in zip(axs.flat, snap_k.items()):
    Mk = snaps[k]
    for j, c in enumerate(colors):
        ax.annotate("", xy=(Mk[0, j], Mk[1, j]), xytext=(0, 0),
                    arrowprops=dict(arrowstyle="->", color=c, lw=2))
    ax.set(xlim=(-1.1, 1.1), ylim=(-1.1, 1.1), aspect="equal",
           xlabel="Mx", ylabel="My", title=title)
    ax.axhline(0, c="lightgray", lw=0.5); ax.axvline(0, c="lightgray", lw=0.5)
for j, c in enumerate(colors):
    axs[0, 0].plot([], [], c=c, label=f"df = {df[fan_idx[j]]:+.1f} Hz")
axs[0, 0].legend(fontsize=7, loc="lower right")
fig.tight_layout()
fig.savefig(fig_dir / "stage1_fan.png", dpi=150)


# ---------------------------------------------------------------- checks
def report(name, ok, detail):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")


after = t > TE / 2
k_C = np.flatnonzero(after)[np.argmax(C[after])]
report("echo time (phase coherence)",
       abs(t[k_C] - TE) <= dt + 1e-12 and C[k_TE] > 0.9999,
       f"max C in (9, 30] ms at {t_ms[k_C]:.3f} ms, C(TE) = {C[k_TE]:.8f}")
# S itself peaks slightly early: near TE the kernel is flat (~1 - (pi B tau)^2/6)
# while exp(-t/T2) still slopes, so the product peaks at tau ~ -3/(T2 (pi B)^2).
k_S = np.flatnonzero(after)[np.argmax(S[after])]
B = N * d_f
print(f"       S max (shifted earlier by T2, expected ~-0.30 ms): at "
      f"{t_ms[k_S]:.3f} ms, shift {t_ms[k_S] - TE * 1e3:+.3f} ms; "
      f"predicted 3/(T2*(pi*B)^2) = {3 / (T2 * (np.pi * B) ** 2) * 1e3:.3f} ms")

expected = np.exp(-TE / T2)
report("echo amplitude", abs(S[k_TE] / expected - 1) < 0.005,
       f"S(TE) = {S[k_TE]:.4f}, exp(-TE/T2) = {expected:.4f}, "
       f"err = {100 * (S[k_TE] / expected - 1):+.3f} %")

err = np.max(np.abs(S - S_analytic))
report("whole curve vs analytic", err < 1e-6,
       f"max |S_sim - S_analytic| = {err:.2e}")

k_p, k_m = k_TE + int(round(0.002 / dt)), k_TE - int(round(0.002 / dt))
ratio, exp_ratio = S[k_p] / S[k_m], np.exp(-0.004 / T2)
report("echo symmetry / T2 decay", abs(ratio / exp_ratio - 1) < 0.01,
       f"S(TE+2)/S(TE-2) = {ratio:.4f}, exp(-4ms/T2) = {exp_ratio:.4f}")

mx, my = M_TE[0].mean(), M_TE[1].mean()
report("echo phase", abs(my) < 1e-3 * abs(mx),
       f"mean Mx = {mx:+.5f}, mean My = {my:+.2e}")
