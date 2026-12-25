"""Phantom columns: per-isochromat T1, T2, b1_scale and run_multislice(columns=...).
Saved runs come from another machine, so they are compared at relative 1e-9 (rounding
gives about 1e-15). Run: python -m pytest -v -s tests/test_phantom.py"""
import json

import numpy as np
import pytest

from src.bloch import P, apply_rf, relax
from src.ext import EXT
from src.phantom import (B1_LEVELS, STRIPES, TISSUES, b1_profile, column, display_image,
                         part_a_columns, part_b_columns)
from src.pulses import g90, sinc_pulse
from src.results_io import MODES, RUNS, run_key
from src.sequence import load_g_opt, run_multislice

N, G = 3, load_g_opt(3, P)
TOL = 1e-9


def saved(path):
    if not path.exists():
        pytest.skip(f"missing {path.name}")
    return {int(k): (v["S"], v["D"]) if isinstance(v, dict) else tuple(v)
            for k, v in json.loads(path.read_text())["per_slice"].items()}


def max_rel(a, b):
    """Largest relative difference in S and D over the slices of two {k: (S, D)}."""
    assert a.keys() == b.keys()
    return max(abs(x / y - 1) for k in a for x, y in zip(a[k], b[k]))


# 1. One gray-matter column is the core run.
@pytest.mark.parametrize("mode", MODES)
def test_gray_column_reproduces_core_run(mode):
    r = run_multislice(13, 0.2, N, mode, G, P, columns=[column("GM")])["columns"][0]["per_tr"][0]
    d = max_rel(r, saved(RUNS / f"{run_key(N, mode, 13, 0.2)}.json"))
    print(f"\n  {mode}: max relative difference to the saved core run = {d:.1e}")
    assert d < TOL


# 2 and 4. Two identical columns with b1_scale = 1.1 agree exactly, and match the
# correction study's saved b1_scale = 1.1 run.
@pytest.mark.parametrize("mode", MODES)
def test_b1_columns_identical_and_match_correction_run(mode):
    cols = run_multislice(13, 0.2, N, mode, G, P, columns=[column("GM", 1.1)] * 2)["columns"]
    a, b = (c["per_tr"][0] for c in cols)
    assert a == b
    d = max_rel(a, saved(EXT / "correction" / "runs" / f"n3_{mode}_b1_1.10.json"))
    print(f"\n  {mode}: max relative difference to the saved b1 = 1.1 run = {d:.1e}")
    assert d < TOL


# 3. Stacking does not mix columns: each equals its own ordinary run (scalar T1, T2, B1),
#    over two TRs so relaxation between TRs counts too.
@pytest.mark.parametrize("mode", MODES)
def test_stack_equals_separate_runs(mode):
    columns = [column("CSF"), column("GM", 0.85), column("WM", 1.15)]
    cols = run_multislice(3, 0.2, N, mode, G, P, n_TR=2, snapshot_before=True, columns=columns)["columns"]
    worst = 0.0
    for c in cols:
        one = run_multislice(3, 0.2, N, mode, G, dict(P, T1=c["T1"], T2=c["T2"]), n_TR=2,
                             snapshot_before=True, b1_scale=c["b1_scale"])
        for i in range(2):
            worst = max(worst, max_rel(c["per_tr"][i], one["per_tr"][i]))
        for k in one["echoes"]:
            assert np.abs(c["echoes"][k] - one["echoes"][k]).max() < 1e-12
            assert np.abs(c["mz_before"][k] - one["mz_before"][k]).max() < 1e-12
    print(f"\n  {mode}: max relative difference, stacked vs separate = {worst:.1e}")
    assert worst < TOL
    # the three columns really do differ
    assert len({round(c["per_tr"][1][2][0], 3) for c in cols}) == 3


def test_relax_per_isochromat():
    M = np.array([[0.3, 0.3], [0.1, 0.1], [-0.5, -0.5]])
    T1, T2 = np.array([4.3, 0.68]), np.array([2.0, 0.092])
    out = relax(M, 0.035, dict(P, T1=T1, T2=T2))
    for i in range(2):
        assert np.allclose(out[:, i], relax(M[:, [i]], 0.035, dict(P, T1=T1[i], T2=T2[i]))[:, 0],
                           rtol=0, atol=1e-15)


# b1_scale acts after the flip-angle calibration: on resonance the flip is b * 90 deg.
def test_b1_per_isochromat_flip():
    b = np.array([0.85, 1.0, 1.15])
    Pn = dict(P, T1=1e12, T2=1e12)
    M = np.zeros((3, 3)); M[2] = 1.0
    out = apply_rf(M, np.zeros(3), sinc_pulse(N, P['tau'], P['dt']), 90, 90, g90(P), 0.0, Pn, b1_scale=b)
    assert np.allclose(out[2], np.cos(np.pi / 2 * b), atol=1e-12)


def test_columns_refuse_global_b1():
    with pytest.raises(AssertionError):
        run_multislice(1, 0.2, N, "sequential", G, P, b1_scale=1.1, columns=[column("GM")])


def test_column_lists_and_sources():
    a, b = part_a_columns(), part_b_columns()
    assert [c["tissue"] for c in a] == list(STRIPES) and all(c["b1_scale"] == 1 for c in a)
    assert len(b) == 27 and 1.0 in B1_LEVELS and B1_LEVELS[0] == 0.85 and B1_LEVELS[-1] == 1.15
    assert (TISSUES["GM"]["T1"], TISSUES["GM"]["T2"]) == (P['T1'], P['T2'])
    assert all(t["source"] for t in TISSUES.values())
    assert abs(0.00152 * 42e6 ** 0.3477 - TISSUES["WM"]["T1"]) < 5e-4      # the cited formula


def test_display_image():
    a = display_image([[1, 2, 3], [4, 5, 6]], part_a_columns(), 20)
    assert a.shape == (2, 60)
    assert np.all(a[1, :20] == 4) and np.all(a[1, 20:40] == 5) and np.all(a[1, 40:] == 6)
    # Part B: a value equal to b1_scale must come back as the B1 profile itself
    cols, b1 = part_b_columns(), b1_profile(60)
    img = display_image([[c["b1_scale"] for c in cols]], cols, 20, b1)
    assert np.allclose(img[0], b1)
    # and each stripe takes its own tissue
    img = display_image([[STRIPES.index(c["tissue"]) for c in cols]], cols, 20, b1)
    assert np.array_equal(img[0], np.repeat([0, 1, 2], 20))
