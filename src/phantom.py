"""Digital phantom: independent columns along x, each a full z-grid with one tissue and
one transmit-field scale (b1_scale). Columns do not interact, so each is one run of the
existing model; sequence.run_multislice(columns=...) runs several in one call.
Part A: three stripes (CSF, gray matter, white matter), b1_scale = 1.
Part B: the same stripes with b1_scale rising linearly across x."""
import numpy as np

# T1, T2 in s at 1 T. Proton density is 1 for every tissue (P['M0']), so tissues differ
# only through relaxation and crosstalk.
TISSUES = {
    "CSF": dict(
        T1=4.300, T2=2.000,
        source="Hopkins et al. 1986, Magn Reson Med 3:303-311, doi 10.1002/mrm.1910030214 "
               "(read from the abstract)",
        note="Human lateral ventricles. T1 4.3 s measured at 6.25, 25.4 and 60.1 MHz with no field "
             "dependence seen; T2 2 s measured at 6.25 and 25.4 MHz only, so its use at 1 T "
             "(42.6 MHz) is an extrapolation."),
    "GM": dict(
        T1=0.809, T2=0.101,
        source="Sakai et al. 2006 (the reproduced paper), which cites Partain et al., Magnetic "
               "Resonance Imaging, Saunders 1988, p. 1082",
        note="Gray matter at 1 T."),
    "WM": dict(
        T1=0.680, T2=0.092,
        source="Bottomley et al. 1984, Med Phys 11:425-448, doi 10.1118/1.595535, as quoted in "
               "O'Reilly & Webb 2022, doi 10.1002/mrm.29009 (PMC9292835); the 1984 paper itself "
               "was not read",
        note="T1 = 0.00152 * f^0.3477 s (SD 17 %) at f = 42e6 Hz; T2 = 92 +- 20 ms. The same "
             "review's gray-matter fit, 0.00362 * f^0.3082, gives 809 ms at 42e6 Hz with T2 = "
             "101 ms, the values Sakai used, so gray and white matter are consistent."),
}
NAMES = {"CSF": "CSF", "GM": "gray matter", "WM": "white matter"}
STRIPES = ("CSF", "GM", "WM")                     # left to right
B1_LEVELS = tuple(np.linspace(0.85, 1.15, 9).round(6).tolist())   # contains 1.0


def column(tissue, b1_scale=1.0):
    t = TISSUES[tissue]
    return dict(tissue=tissue, T1=t["T1"], T2=t["T2"], b1_scale=float(b1_scale))


def part_a_columns():
    """One column per tissue; identical columns of a stripe are only tiled for display."""
    return [column(t) for t in STRIPES]


def part_b_columns(levels=B1_LEVELS):
    """Every tissue at every B1 level (3 x 9 = 27 columns), tissue by tissue."""
    return [column(t, b) for t in STRIPES for b in levels]


def b1_profile(width, lo=B1_LEVELS[0], hi=B1_LEVELS[-1]):
    """Part B's b1_scale at each display column: linear across the whole image."""
    return np.linspace(lo, hi, width)


def display_image(values, columns, stripe_width=20, b1=None):
    """Pseudo-image (rows x 3*stripe_width) from per-column values.
    values: rows x ncol (e.g. slice x column), in the order of `columns`.
    b1=None (Part A): tile each tissue's single column over its stripe.
    b1 = array of length 3*stripe_width (Part B): each display column takes its tissue's
    values, interpolated linearly in b1_scale between the simulated levels."""
    values = np.asarray(values, float)
    assert values.shape[1] == len(columns), "one value column per phantom column"
    out = np.empty((values.shape[0], len(STRIPES) * stripe_width))
    for i, t in enumerate(STRIPES):
        idx = [c for c, col in enumerate(columns) if col["tissue"] == t]
        x = slice(i * stripe_width, (i + 1) * stripe_width)
        if b1 is None:
            assert len(idx) == 1, "several columns per tissue: pass b1"
            out[:, x] = values[:, idx]
        else:
            idx.sort(key=lambda c: columns[c]["b1_scale"])
            levels = [columns[c]["b1_scale"] for c in idx]
            bx = np.asarray(b1, float)[x]
            assert bx.min() >= levels[0] - 1e-9 and bx.max() <= levels[-1] + 1e-9, "b1 outside the levels"
            for r in range(values.shape[0]):
                out[r, x] = np.interp(bx, levels, values[r, idx])
    return out
