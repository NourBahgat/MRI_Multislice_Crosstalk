"""Stage 4 side study: which 180 gradient scale g for n = 2 reproduces the paper's
signal ratio S0(n=2)/S0(n=3) = 771.08/779.92 = 0.9887?
Raising g narrows the refocused slice, which lowers S0. The default g_opt rule is not
changed; the match is stored separately as "n2_paper_match" in results/g180.json.
Run from the project root: .venv/Scripts/python.exe -m experiments.stage4_g_match"""
import numpy as np

from src.bloch import P
from src.metrics import fwhm, slice_metrics
from src.sequence import (Z_GRID as z, K, equilibrium, spin_echo, tile_grid,
                          voxel_avg, read_g180, write_g180, G180_PATH)

TARGET = 771.08 / 779.92
G_REF = 0.675                           # reference: n = 3 at its g_opt
GS = np.round(np.arange(0.45, 1.00 + 1e-9, 0.025), 3)


def echo(n, g):
    """Voxel-averaged echo of the slice at z = 0 (3 x Nz), with K crusher copies."""
    zt = tile_grid(z, K)
    return voxel_avg(spin_echo(equilibrium(zt.size, P), zt, n, 0.0, g, P, K)[0], K)


S_ref = slice_metrics(echo(3, G_REF), z, 0.0, P['thk'])[0]
print(f"reference S0(n=3, g={G_REF}) = {S_ref:.4f}; target ratio = {TARGET:.4f}\n")
print(f"{'g':>6} {'echo FWHM':>10} {'S0/S0ref':>9}")
rows = []
for g in GS:
    Me = echo(2, g)
    fw = fwhm(z, np.hypot(Me[0], Me[1]))
    ratio = slice_metrics(Me, z, 0.0, P['thk'])[0] / S_ref
    rows.append((float(g), fw, ratio))
    print(f"{g:6.3f} {fw * 1e3:8.3f}mm {ratio:9.4f}")

g_best, fw_best, r_best = min(rows, key=lambda r: abs(r[2] - TARGET))
print(f"\nclosest to {TARGET:.4f}: g = {g_best:.3f} (ratio {r_best:.4f}, "
      f"echo FWHM {fw_best * 1e3:.3f} mm)")

d = read_g180()
d["n2_paper_match"] = dict(
    g=g_best, ratio=round(r_best, 6), target=round(TARGET, 6),
    echo_fwhm_mm=round(fw_best * 1e3, 6),
    rule="g in the scan whose S0(n=2, g)/S0(n=3, g=0.675) is closest to 771.08/779.92 (paper)",
    g_min=float(GS[0]), g_max=float(GS[-1]), g_step=0.025,
    scan=dict(g=[r[0] for r in rows], echo_fwhm_mm=[round(r[1] * 1e3, 6) for r in rows],
              ratio=[round(r[2], 6) for r in rows]))
write_g180(d)
print(f"saved n2_paper_match to {G180_PATH}")
