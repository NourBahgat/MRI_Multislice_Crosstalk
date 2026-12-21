"""Stage 4: single-slice spin echo. Optimise the 180 gradient, then report the
slice signal S0 and the phase dispersion D0 for sinc pulses with n = 2, 3, 4.
Run from the project root: .venv/Scripts/python.exe -m experiments.stage4_single_slice [--rescan]
g_opt and the scans are cached in results/g180.json; --rescan recomputes them."""
import argparse
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from src.bloch import P, apply_rf
from src.metrics import fwhm, slice_metrics
from src.pulses import sinc_pulse, g90
from src.sequence import (Z_GRID as z, equilibrium, excite, optimise_g180,
                          spin_echo, tile_grid, voxel_avg, g180_settings,
                          load_g_opt, read_g180, write_g180, G180_PATH)

NS = (2, 3, 4)
PAPER_S = {2: 771.08, 3: 779.92, 4: 747.85}
fig_dir = Path(__file__).resolve().parent.parent / "figures"


def echo(n, g, K=4):
    zt = tile_grid(z, K)
    return voxel_avg(spin_echo(equilibrium(zt.size, P), zt, n, 0.0, g, P, K)[0], K)


ap = argparse.ArgumentParser()
ap.add_argument("--rescan", action="store_true", help="recompute g_opt and overwrite the cache")
args = ap.parse_args()


def scan_from_cache():
    """{n: (g_opt, gs, fws, f90)} from results/g180.json, or None if missing/stale."""
    try:
        d = read_g180()
        return {n: (load_g_opt(n, P), np.array(d["scan"][str(n)]["g"]),
                    np.array(d["scan"][str(n)]["echo_fwhm_mm"]) * 1e-3,
                    d["f90_mm"][str(n)] * 1e-3) for n in NS}
    except (FileNotFoundError, ValueError, KeyError) as e:
        print(f"cache not usable ({type(e).__name__}): rescanning")
        return None


scans = None if args.rescan else scan_from_cache()
if scans is None:
    scans = {n: optimise_g180(n, P) for n in NS}
    d = read_g180()                     # keep other entries (e.g. n2_paper_match)
    d.update(g180_settings(P))
    d["g_opt"] = {str(n): float(scans[n][0]) for n in NS}
    d["f90_mm"] = {str(n): round(float(scans[n][3]) * 1e3, 6) for n in NS}
    d["scan"] = {str(n): {"g": [float(g) for g in scans[n][1]],
                          "echo_fwhm_mm": [round(float(f) * 1e3, 6) for f in scans[n][2]]}
                 for n in NS}
    write_g180(d)
    print(f"saved {G180_PATH}")
else:
    print(f"loaded g_opt from {G180_PATH}")

res = {}
for n in NS:
    g_opt, gs, fws, f90 = scans[n]
    Mx90 = excite(equilibrium(z.size, P), z, n, 0.0, P)       # 90 + rephase, K irrelevant
    E1, Eopt = echo(n, 1.0), echo(n, g_opt)
    S0, D4 = slice_metrics(Eopt, z, 0.0, P['thk'])
    D1 = slice_metrics(echo(n, g_opt, K=1), z, 0.0, P['thk'])[1]
    # 180 alone from equilibrium: Mz = cos(local flip) shows the refocusing profile,
    # and how far it reaches into the neighbouring slices.
    Mz180 = apply_rf(equilibrium(z.size, P), z, sinc_pulse(n, P['tau'], P['dt']),
                     180, 0, g_opt * g90(P), 0.0, P)[2]
    res[n] = dict(g_opt=g_opt, gs=gs, fws=fws, f90=f90, S0=S0, D4=D4, D1=D1,
                  m90=np.hypot(Mx90[0], Mx90[1]), e1=np.hypot(E1[0], E1[1]),
                  eopt=np.hypot(Eopt[0], Eopt[1]), Mz180=Mz180,
                  fw1=fwhm(z, np.hypot(E1[0], E1[1])), fwopt=fwhm(z, np.hypot(Eopt[0], Eopt[1])))

# ---------------------------------------------------------------- table
print(f"{'n':>2} {'g_opt':>6} {'f90':>7} {'FWHM g=1':>9} {'FWHM gopt':>10} "
      f"{'S0':>8} {'D0 K=4':>7} {'D0 K=1':>7} {'S0/S0(3)':>9} {'paper':>7}")
for n in NS:
    r = res[n]
    print(f"{n:>2} {r['g_opt']:6.3f} {r['f90'] * 1e3:6.3f}mm {r['fw1'] * 1e3:7.3f}mm "
          f"{r['fwopt'] * 1e3:8.3f}mm {r['S0']:8.3f} {r['D4']:6.2f}d {r['D1']:6.2f}d "
          f"{r['S0'] / res[3]['S0']:9.4f} {PAPER_S[n] / PAPER_S[3]:7.4f}")

# ---------------------------------------------------------------- echo profiles
zm, h = z * 1e3, P['thk'] / 2 * 1e3
fig, axs = plt.subplots(2, 3, figsize=(13, 7), sharey="row")
for col, n in enumerate(NS):
    r = res[n]
    ax = axs[0, col]
    ax.axvspan(-h, h, color="0.88", label="nominal slice")
    ax.plot(zm, r['m90'], c="gray", label="after 90 + rephase")
    ax.plot(zm, r['e1'], "--", c="C1", label="echo, g = 1")
    ax.plot(zm, r['eopt'], c="C0", label=f"echo, g_opt = {r['g_opt']:.3f}")
    ax.set(title=f"n = {n}", xlim=(-10, 10), xlabel="z (mm)")
    ax.legend(fontsize=7, loc="upper right")

    ax = axs[1, col]
    for c in (-6, 6):                   # neighbours: 5 mm slices with a 1 mm (20 %) gap
        ax.axvspan(c - h, c + h, color="0.95")
    ax.axvspan(-h, h, color="0.85")
    ax.plot(zm, r['Mz180'])
    ax.set(xlim=(-15, 15), xlabel="z (mm)", title=f"180 alone, g_opt*G90 (n = {n})")
axs[0, 0].set_ylabel("|Mxy|")
axs[1, 0].set_ylabel("Mz")
fig.tight_layout()
fig.savefig(fig_dir / "stage4_echo.png", dpi=150)

# ---------------------------------------------------------------- g scan
fig, ax = plt.subplots(figsize=(7, 4.5))
for i, n in enumerate(NS):
    r = res[n]
    ax.plot(r['gs'], r['fws'] * 1e3, "o-", ms=3, c=f"C{i}", label=f"n = {n}")
    ax.axhline(0.95 * r['f90'] * 1e3, ls="--", c=f"C{i}", lw=0.8)
    ax.axvline(r['g_opt'], ls=":", c=f"C{i}", lw=0.8)
ax.set(xlabel="g (180 gradient / G90)", ylabel="echo FWHM (mm)",
       title="Echo slice width vs 180 gradient (dashed: 0.95 f90, dotted: g_opt)")
ax.legend()
fig.tight_layout()
fig.savefig(fig_dir / "stage4_g_scan.png", dpi=150)
print("saved figures/stage4_echo.png, figures/stage4_g_scan.png")
