"""Part C of the phantom extension: synthetic images built from the 1D crosstalk model.
No new Bloch simulation: every pixel of a brain plane takes the saved Part A / Part B signal
of its tissue (src/synth.py). They are not simulated acquisitions: same anatomy in every
slice, tissues uniform along z, no readout, no noise.
Settled images use TR 20 for Part A, and TR 20-40 (CSF) or TR 6 (gray, white) for Part B.
Anatomy: data/brainweb/phantom_1.0mm_normal_crisp.rawb (not in the repository; see README),
or an ellipse phantom if the file is missing (the figures then say so).
Outputs: results/ext/phantom/synthetic.npz and figures/ext/phantom/synthetic/C1-C5.
Run after experiments.ext_phantom: python -m experiments.ext_phantom_images"""
import sys

import matplotlib.pyplot as plt
import numpy as np

from experiments.ext_phantom import (DIV, FIG, INK2, KS, N_TR, NS, OUT, SEQ, model_factor, pass_tr, signals)
from src.ext import ROOT
from src.phantom import B1_LEVELS, STRIPES, b1_profile, column
from src.results_io import MODES
from src.synth import BRAINWEB_Z0, LABEL, ellipse_plane, labels_to_tissue, load_plane, synth_images

BRAINWEB = ROOT / "data" / "brainweb" / "phantom_1.0mm_normal_crisp.rawb"
PLANE = 90                              # z = +18 mm: large ventricles, all three tissues
CFIG = FIG / "synthetic"
PASS = {False: "first pass", True: "settled"}
GREY = plt.get_cmap("gray").with_extremes(bad="black")
RESID, LOSS = DIV.with_extremes(bad="white"), SEQ.with_extremes(bad="white")


def anatomy():
    if BRAINWEB.exists():
        t = labels_to_tissue(load_plane(BRAINWEB, PLANE))
        name = f"BrainWeb plane z = {PLANE + BRAINWEB_Z0:+d} mm"
    else:
        t, name = labels_to_tissue(ellipse_plane()), "ELLIPSE PHANTOM (BrainWeb file missing)"
    r, c = np.nonzero(t)                # crop to the brain, 2 pixels of margin
    return np.pad(t[r.min():r.max() + 1, c.min():c.max() + 1], 2), name


def part_a(tmap, mode, settled):
    """(images, single-slice reference image, model factors) with b1_scale 1."""
    tr = N_TR if settled else 1
    sig = {t: signals(mode, column(t), tr) for t in STRIPES}
    img = synth_images({t: {1.0: S} for t, (S, _) in sig.items()}, tmap)
    ref = synth_images({t: {1.0: np.full(NS, S0)} for t, (_, S0) in sig.items()}, tmap)[0]
    return img, ref, model_factor(mode, tr)


def part_b(tmap, b1_map, mode, settled):
    """Residual S_corr / S0 - 1 (%) when b1_scale varies over the image."""
    num, ref = {}, {}
    for t in STRIPES:
        num[t], ref[t] = {}, {}
        for b in B1_LEVELS:
            tr = pass_tr(column(t, b), settled)
            S, S0 = signals(mode, column(t, b), tr)
            num[t][b], ref[t][b] = S / model_factor(mode, tr), np.full(NS, S0)
    return ratio(synth_images(num, tmap, b1_map), synth_images(ref, tmap, b1_map)) - 100


def ratio(a, b):
    """100 a / b inside the brain, NaN outside."""
    return 100 * np.divide(a, b, out=np.full(np.broadcast_shapes(a.shape, b.shape), np.nan), where=b > 0)


def show(ax, img, cmap, lo, hi):
    im = ax.imshow(img, cmap=cmap, vmin=lo, vmax=hi, interpolation="nearest")
    ax.set(xticks=[], yticks=[])
    ax.spines[:].set_visible(False)
    return im


def montage(name, rows, title):
    """rows: list of (label, 13 images, cmap, lo, hi, colorbar label)."""
    fig, axes = plt.subplots(len(rows), NS, figsize=(20, 0.7 + 2.0 * len(rows)), layout="constrained")
    for i, (row, (label, imgs, cmap, lo, hi, cbar)) in enumerate(zip(axes, rows)):
        for k, ax in zip(KS, row):
            im = show(ax, imgs[k - 1], cmap, lo, hi)
            if i == 0:
                ax.set_title(f"slice {k}")
        row[0].set_ylabel(label, fontsize=11)
        fig.colorbar(im, ax=row, label=cbar, pad=0.005, aspect=12)
    fig.suptitle(title, fontsize=14)
    fig.savefig(CFIG / name, dpi=130)
    plt.close(fig)


def main():
    CFIG.mkdir(parents=True, exist_ok=True)
    tmap, name = anatomy()
    b1_map = np.tile(b1_profile(tmap.shape[1]), (tmap.shape[0], 1))
    note = f"synthetic images built from the 1D crosstalk model, {name}"
    A = {(m, s): part_a(tmap, m, s) for m in MODES for s in PASS}
    B = {(m, s): part_b(tmap, b1_map, m, s) for m in MODES for s in PASS}
    out = dict(tissue_map=tmap, b1_map=b1_map)
    for (m, s), (img, ref, r) in A.items():
        tag = f"{m}_{'settled' if s else 'first'}"
        out |= {f"{tag}_images": img, f"{tag}_reference": ref, f"{tag}_model_factor": r,
                f"{tag}_partB_residual_pct": B[m, s]}
    np.savez_compressed(OUT / "synthetic.npz", **out)

    for s, fname, what in ((False, "C1_first_pass.png", "C1. First pass"),
                           (True, "C2_settled.png", f"C2. Settled (TR {N_TR})")):
        top = max(A[m, s][1].max() for m in MODES)
        rows = [(f"{m}\nabsolute", np.where(tmap > 0, A[m, s][0], np.nan), GREY, 0, top, "signal") for m in MODES]
        rows += [(f"{m}\n% of S0", ratio(A[m, s][0], A[m, s][1]), GREY, 90, 100, "% of own S0") for m in MODES]
        montage(fname, rows, f"{what}: {note}")

    rows = []
    for s in PASS:
        diff = {m: np.where(tmap > 0, A[m, s][0] - A[m, s][1], np.nan) for m in MODES}
        lo = min(np.nanmin(d) for d in diff.values())
        rows += [(f"{m}\n{PASS[s]}", diff[m], LOSS, lo, 0, "signal lost") for m in MODES]
    montage("C3_loss.png", rows, f"C3. Each slice minus its single-slice reference: {note}")

    fig, axes = plt.subplots(4, 6, figsize=(12.5, 11.5), layout="constrained")
    for n_row, (row, (m, s)) in enumerate(zip(axes, A)):
        img, ref, r = A[m, s]
        before, after = ratio(img, ref), ratio(img / r[:, None, None], ref)
        for i, k in enumerate((6, 7)):
            g = show(row[i], before[k - 1], GREY, 90, 100)
            show(row[2 + i], after[k - 1], GREY, 90, 100)
            d = show(row[4 + i], after[k - 1] - 100, RESID, -2, 2)
            if n_row == 0:
                for j, w in ((i, "before"), (2 + i, "after"), (4 + i, "error left")):
                    row[j].set_title(f"{w}, slice {k}")
        row[0].set_ylabel(f"{m}\n{PASS[s]}", fontsize=11)
    fig.colorbar(g, ax=axes[:, :4], location="bottom", label="% of own S0", shrink=0.5, pad=0.01)
    fig.colorbar(d, ax=axes[:, 4:], location="bottom", label="S_corr / S0 - 1 (%)", pad=0.01)
    fig.suptitle(f"C4. Correction with the gray-matter model\n{note}", fontsize=12)
    fig.savefig(CFIG / "C4_corrected.png", dpi=140)
    plt.close(fig)

    fig, axes = plt.subplots(2, 5, figsize=(12.5, 6.8), layout="constrained")
    for row, s in zip(axes, PASS):
        bm = show(row[0], np.where(tmap > 0, b1_map, np.nan), LOSS.reversed(), 0.85, 1.15)
        row[0].set_title("B1 map")
        row[0].set_ylabel(PASS[s], fontsize=11)
        for j, (m, k) in enumerate((m, k) for m in MODES for k in (6, 7)):
            d = show(row[1 + j], B[m, s][k - 1], RESID, -6, 6)
            row[1 + j].set_title(f"{m}, slice {k}")
    fig.colorbar(bm, ax=axes[:, 0], location="bottom", label="B1 scale", pad=0.01)
    fig.colorbar(d, ax=axes[:, 1:], location="bottom", label="S_corr / S0 - 1 (%)", shrink=0.5, pad=0.01)
    fig.suptitle(f"C5. Error left after correction when B1 varies from left to right\n{note}", fontsize=12)
    fig.savefig(CFIG / "C5_b1_residual.png", dpi=140)
    plt.close(fig)

    # check the lookup end to end: one pixel of each tissue against the saved run
    for t in STRIPES:
        y, x = np.argwhere(tmap == LABEL[t])[0]
        ok = all(np.array_equal(A[m, s][0][:, y, x], signals(m, column(t), N_TR if s else 1)[0]) for m, s in A)
        print(f"{t}: {(tmap == LABEL[t]).sum()} pixels; one pixel equals the saved S_k in every image: {ok}")
    print(f"anatomy: {name}; image size {tmap.shape}; figures in {CFIG}")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main()
