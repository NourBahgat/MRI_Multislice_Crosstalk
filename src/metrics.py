"""Slice profile and signal metrics."""
import numpy as np


def fwhm_edges(z, m):
    """Outermost half-maximum crossings of profile m(z), linearly interpolated."""
    h = m.max() / 2
    idx = np.flatnonzero(m >= h)
    i0, i1 = idx[0], idx[-1]
    zl = np.interp(h, [m[i0 - 1], m[i0]], [z[i0 - 1], z[i0]])
    zr = np.interp(h, [m[i1 + 1], m[i1]], [z[i1 + 1], z[i1]])
    return zl, zr


def fwhm(z, m):
    """Full width at half maximum of profile m(z) (same units as z)."""
    zl, zr = fwhm_edges(z, m)
    return zr - zl


def slice_metrics(Me, z, zk, thk):
    """Signal and phase dispersion of the slice centred at zk (thickness thk).
    Me is 3 x Nz (voxel-averaged echo magnetisation).
    S: the receiver adds the transverse vectors of all isochromats in the slice,
       S = |sum Mx + i sum My| (Eq. 1). Phase spread reduces S.
    D: RMS spread of the per-isochromat phase phi = arctan(My/|Mx|) (Eqs. 2-4)."""
    sel = np.abs(z - zk) <= thk / 2 + 1e-12
    Mx, My = Me[0, sel], Me[1, sel]
    S = np.hypot(Mx.sum(), My.sum())
    phi = np.degrees(np.arctan(My / np.abs(Mx)))
    D = np.sqrt(np.mean((phi.mean() - phi) ** 2))
    return S, D
