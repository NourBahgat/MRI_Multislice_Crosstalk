"""Synthetic images (src/synth.py). Run: python -m pytest -v -s tests/test_synth.py"""
import numpy as np
import pytest

from src.phantom import B1_LEVELS, STRIPES
from src.synth import BRAINWEB_SHAPE, LABEL, ellipse_plane, labels_to_tissue, load_plane, synth_images

RNG = np.random.default_rng(1)
RES = {t: {b: RNG.uniform(5, 80, 13) for b in B1_LEVELS} for t in STRIPES}
MAP = labels_to_tissue(ellipse_plane(60, 50))


def test_pixel_equals_tissue_signal():
    img = synth_images(RES, MAP)
    assert img.shape == (13, 60, 50)
    for t in STRIPES:
        px = MAP == LABEL[t]
        assert px.any()
        for k in range(13):
            assert np.all(img[k, px] == RES[t][1.0][k])
    assert np.all(img[:, MAP == 0] == 0)


def test_uniform_plane_is_constant():
    img = synth_images(RES, np.full((8, 9), LABEL["WM"]))
    assert all(np.all(img[k] == RES["WM"][1.0][k]) for k in range(13))


def test_b1_one_equals_part_a():
    assert np.array_equal(synth_images(RES, MAP, np.ones(MAP.shape)), synth_images(RES, MAP))


def test_b1_interpolation():
    linear = {t: {b: np.full(13, 10 * b) for b in B1_LEVELS} for t in STRIPES}
    b1 = np.tile(np.linspace(0.85, 1.15, 50), (60, 1))
    assert np.allclose(synth_images(linear, MAP, b1)[4], np.where(MAP > 0, 10 * b1, 0))
    with pytest.raises(AssertionError):
        synth_images(linear, MAP, b1 + 0.1)


def test_labels_to_tissue():
    assert labels_to_tissue(np.arange(10)).tolist() == [0, 1, 2, 3, 0, 0, 0, 0, 0, 0]


def test_load_plane(tmp_path):
    vol = np.zeros(BRAINWEB_SHAPE, np.uint8)
    vol[90, 216, 5] = 3                 # most anterior row of plane 90
    vol.tofile(tmp_path / "v.rawb")
    p = load_plane(tmp_path / "v.rawb", 90)
    assert p.shape == (217, 181) and p[0, 5] == 3 and p.sum() == 3
    (tmp_path / "bad").write_bytes(b"123")
    with pytest.raises(AssertionError):
        load_plane(tmp_path / "bad", 0)


def test_noise_level_and_same_noise_in_every_slice():
    flat = {t: {1.0: np.full(13, 40.0)} for t in STRIPES}
    img = synth_images(flat, np.full((128, 128), LABEL["WM"]), snr=40)
    assert abs(img[0].std() - 1.0) < 0.03                       # 40 / 40
    assert np.array_equal(img[0], img[7])
    assert np.allclose(synth_images(RES, MAP, k_keep=1000), synth_images(RES, MAP))   # all of k-space
