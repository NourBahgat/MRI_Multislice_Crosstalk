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


REGIONS = ("nominal", "central80", "fwhm", "mag50")


def region_mask(Me, z, zk, thk, region="nominal"):
    """Which positions count as 'the slice' for the metrics.
    nominal:   |z - zk| <= thk/2 (default)
    central80: |z - zk| <= 0.4 thk (central 80 % of the nominal slice)
    fwhm:      between the half-maximum edges of this slice's echo |Mxy|
    mag50:     every position with |Mxy| >= 50 % of the slice's maximum
    fwhm and mag50 look only within |z - zk| <= thk, so neighbouring slices are excluded."""
    d = np.abs(z - zk)
    if region == "nominal":
        return d <= thk / 2 + 1e-12
    if region == "central80":
        return d <= 0.4 * thk + 1e-12
    win = d <= thk + 1e-12
    mxy = np.hypot(Me[0], Me[1])
    if region == "fwhm":
        # Contiguous run of positions >= half max that contains the slice centre,
        # with interpolated edges; clipped to the window if the profile never drops
        # below half there (e.g. without crushers or spoiler).
        zw, mw = z[win], mxy[win]
        hmax = mw.max() / 2
        i = int(np.argmin(np.abs(zw - zk)))
        if mw[i] < hmax:
            i = int(np.argmax(mw))
        lo, hi = i, i
        while lo > 0 and mw[lo - 1] >= hmax:
            lo -= 1
        while hi < mw.size - 1 and mw[hi + 1] >= hmax:
            hi += 1
        zl = np.interp(hmax, [mw[lo - 1], mw[lo]], [zw[lo - 1], zw[lo]]) if lo > 0 else zw[0]
        zr = np.interp(hmax, [mw[hi + 1], mw[hi]], [zw[hi + 1], zw[hi]]) if hi < mw.size - 1 else zw[-1]
        return (z >= zl) & (z <= zr)
    if region == "mag50":
        return win & (mxy >= 0.5 * mxy[win].max())
    raise ValueError(region)


def slice_metrics(Me, z, zk, thk, region="nominal"):
    """Signal and phase dispersion of the slice centred at zk (thickness thk).
    Me is 3 x Nz (voxel-averaged echo magnetisation).
    S: the receiver adds the transverse vectors of all isochromats in the slice,
       S = |sum Mx + i sum My| (Eq. 1). Phase spread reduces S.
    D: RMS spread of the per-isochromat phase phi = arctan(My/|Mx|) (Eqs. 2-4).
    region: which positions count as the slice (see region_mask)."""
    sel = region_mask(Me, z, zk, thk, region)
    Mx, My = Me[0, sel], Me[1, sel]
    S = np.hypot(Mx.sum(), My.sum())
    phi = np.degrees(np.arctan(My / np.abs(Mx)))
    D = np.sqrt(np.mean((phi.mean() - phi) ** 2))
    return S, D


def summarise(per_slice, S0):
    """Summary of one multislice run. per_slice = {k: (S, D)}; S0 = single-slice signal.
    mean_pct: mean S as % of S0. sd: sample SD (ddof=1) of S. cv_pct: SD/mean (%), the
    slice-to-slice non-uniformity. odd_pct, even_pct: class means as % of S0
    (interleaved: odd slices go first and are clean, even slices are damaged).
    rest_pct: mean of slices 2..NS as % of S0 (sequential: slice 1 is clean)."""
    ks = sorted(per_slice)
    S = np.array([per_slice[k][0] for k in ks])
    sd = S.std(ddof=1) if S.size > 1 else 0.0

    def pct(sel):
        v = [per_slice[k][0] for k in ks if sel(k)]
        return 100 * np.mean(v) / S0 if v else np.nan

    return dict(mean_pct=100 * S.mean() / S0, sd=sd, sd_pct=100 * sd / S0,
                cv_pct=100 * sd / S.mean(), odd_pct=pct(lambda k: k % 2 == 1),
                even_pct=pct(lambda k: k % 2 == 0), rest_pct=pct(lambda k: k >= 2))


def improvement(rel_best, rel_other):
    """Improvement in percentage points (guide section 9.6): 100 * (rel_best - rel_other),
    where rel = value / single-slice value (e.g. mean S / S0)."""
    return 100 * (rel_best - rel_other)


def two_level_sd(clean, damaged, n_clean, n_damaged):
    """Sample SD (ddof=1) of a set made of n_clean values equal to `clean` and
    n_damaged values equal to `damaged` (guide section 8.2):
        SD = |clean - damaged| * sqrt(n_clean * n_damaged / (N (N - 1))),  N = n_clean + n_damaged."""
    N = n_clean + n_damaged
    return abs(clean - damaged) * np.sqrt(n_clean * n_damaged / (N * (N - 1)))
