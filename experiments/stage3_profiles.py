"""Stage 3: sinc pulse envelopes and the slice profiles they excite.
Run from the project root: .venv/Scripts/python.exe -m experiments.stage3_profiles"""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from src.bloch import P, apply_rf, grad_lobe
from src.pulses import sinc_pulse, g90, small_tip_profile

NS = (2, 3, 4)
z = np.arange(-15e-3, 15e-3 + 1e-9, 0.05e-3)     # spin positions (m)

fig, axs = plt.subplots(2, 3, figsize=(13, 7), sharey="row")
for col, n in enumerate(NS):
    shape = sinc_pulse(n, P['tau'], P['dt'])
    t, a = shape
    G, Tp = g90(P), 2 * n * P['tau']

    # 90 deg excitation under the slice-select gradient, starting from equilibrium.
    M = np.zeros((3, z.size)); M[2] = P['M0']
    M = apply_rf(M, z, shape, 90, 90, G, 0.0, P)
    # Rephasing lobe (area -G*Tp/2) removes the linear phase ramp across the slice.
    M = grad_lobe(M, z, -G * Tp / 2)
    mxy = np.hypot(M[0], M[1])

    # Small-tip (Fourier) prediction for a 10 deg pulse, scaled to the 90 deg peak.
    # Differences in shape show the nonlinearity of the Bloch equation at 90 deg.
    st = small_tip_profile(shape, 10, G, z, P['dt'], P['M0'])
    st *= mxy.max() / st.max()

    ax = axs[0, col]
    ax.plot(t * 1e3, a)
    ax.axhline(0, c="lightgray", lw=0.5)
    ax.set(title=f"sinc, n = {n} (Tp = {Tp * 1e3:.1f} ms)", xlabel="t (ms)")

    ax = axs[1, col]
    ax.axvspan(-P['thk'] / 2 * 1e3, P['thk'] / 2 * 1e3, color="0.9", label="nominal 5 mm")
    ax.plot(z * 1e3, mxy, label="90 deg + rephase")
    ax.plot(z * 1e3, st, "--", label="small-tip 10 deg (scaled)")
    ax.set(xlabel="z (mm)")

axs[0, 0].set_ylabel("a(t)")
axs[1, 0].set_ylabel("|Mxy|")
axs[1, 0].legend(fontsize=8, loc="upper left")
fig.tight_layout()
out = Path(__file__).resolve().parent.parent / "figures" / "stage3_profiles.png"
fig.savefig(out, dpi=150)
print(f"saved {out}")
