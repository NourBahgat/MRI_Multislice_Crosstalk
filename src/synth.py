"""Synthetic images built from the 1D crosstalk model (Part C of the phantom extension).
They are a lookup, not a simulated acquisition: pixel (y, x) of image k takes the simulated
in-plane signal S_k of its tissue. The same anatomical plane is used for all slices, so every
pixel's column along z is one tissue, which is what Part A simulates.
Anatomy: BrainWeb normal brain, discrete model (McGill), 1 mm voxels, 'raw byte' format,
181 x 217 x 181 (x, y, z). Labels (BrainWeb site): 0 background, 1 CSF, 2 grey matter,
3 white matter, 4 fat, 5 muscle/skin, 6 skin, 7 skull, 8 glial matter, 9 connective."""
from pathlib import Path

import numpy as np

BRAINWEB_SHAPE = (181, 217, 181)        # z, y, x (x varies fastest in the file)
BRAINWEB_Z0 = -72                       # mm, z of plane 0
LABEL = {"CSF": 1, "GM": 2, "WM": 3}


def load_plane(path, index):
    """Axial plane `index` (0-180) of the BrainWeb discrete model, as labels (217 x 181).
    Rows run from anterior (top) to posterior."""
    vol = np.fromfile(Path(path), np.uint8)
    assert vol.size == np.prod(BRAINWEB_SHAPE) and vol.max() <= 9, "not the 1 mm raw-byte discrete model"
    return vol.reshape(BRAINWEB_SHAPE)[index, ::-1].copy()


def ellipse_plane(ny=217, nx=181):
    """Fallback anatomy when BrainWeb is not available: white matter with a gray-matter rim
    and two CSF ventricles, drawn with ellipses (same labels)."""
    y, x = np.mgrid[:ny, :nx]
    y, x = (y - (ny - 1) / 2) / (ny / 2), (x - (nx - 1) / 2) / (nx / 2)

    def inside(cx, cy, rx, ry):
        return ((x - cx) / rx) ** 2 + ((y - cy) / ry) ** 2 <= 1

    out = np.zeros((ny, nx), np.uint8)
    out[inside(0, 0, 0.76, 0.80)] = LABEL["GM"]
    out[inside(0, 0, 0.64, 0.70)] = LABEL["WM"]
    for cx in (-0.17, 0.17):
        out[inside(cx, -0.05, 0.10, 0.28)] = LABEL["CSF"]
    return out


def labels_to_tissue(labels):
    """Keep CSF, gray and white matter (1-3); every other label becomes 0 (no signal)."""
    labels = np.asarray(labels)
    return np.where(np.isin(labels, list(LABEL.values())), labels, 0)


def synth_images(results, tissue_map, b1_map=None, k_keep=None, snr=None, seed=0):
    """Images (n_slices, ny, nx).
    results: {tissue: {b1_scale: signal of every slice}}, e.g. {'CSF': {1.0: S}, ...}.
    b1_map: None = b1_scale 1 everywhere, else ny x nx; each pixel then interpolates linearly
      between its tissue's simulated B1 levels.
    Optional realism, off by default:
    k_keep: keep only the central k-space points, |k| < k_keep/2 in x and y (the rest is set
      to 0), which blurs the image to a k_keep-like resolution.
    snr: add complex Gaussian noise in k-space, sized so that the real and imaginary noise in
      the image have SD = (mean white-matter signal at b1_scale 1) / snr. Every image gets the
      same noise (same seed), so images differ only through crosstalk. Returns magnitudes."""
    tissue_map = np.asarray(tissue_map)
    n = len(next(iter(next(iter(results.values())).values())))
    img = np.zeros((n, *tissue_map.shape))
    for t, levels in results.items():
        px = tissue_map == LABEL[t]
        if b1_map is None:
            img[:, px] = np.asarray(levels[1.0], float)[:, None]
            continue
        b = np.array(sorted(levels))
        bx = np.asarray(b1_map, float)[px]
        assert bx.size == 0 or (bx.min() >= b[0] - 1e-9 and bx.max() <= b[-1] + 1e-9), "b1 outside the levels"
        for k in range(n):
            img[k, px] = np.interp(bx, b, [levels[x][k] for x in b])
    if k_keep is None and snr is None:
        return img
    ny, nx = tissue_map.shape
    ksp = np.fft.fftshift(np.fft.fft2(img), axes=(1, 2))
    keep = np.ones((ny, nx), bool)
    if k_keep is not None:
        d = [np.abs(np.arange(m) - m // 2) for m in (ny, nx)]
        half = k_keep / 2              
        keep = (d[0][:, None] < half) & (d[1][None] < half)
    if snr is not None:
        sd = np.mean(results["WM"][1.0]) / snr * ny * nx / np.sqrt(keep.sum())
        rng = np.random.default_rng(seed)
        ksp = ksp + sd * (rng.standard_normal((ny, nx)) + 1j * rng.standard_normal((ny, nx)))
    return np.abs(np.fft.ifft2(np.fft.ifftshift(ksp * keep, axes=(1, 2))))
