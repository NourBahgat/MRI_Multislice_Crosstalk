"""Acquisition order tests (n = 3, gap 20 %, first pass, g from results/g180.json).
Run: .venv/Scripts/python.exe -m pytest -v -s tests"""
from functools import lru_cache

import numpy as np

from src.bloch import P
from src.metrics import summarise
from src.sequence import load_g_opt, run_multislice

N, GAP = 3, 0.2
G = load_g_opt(N, P)


@lru_cache(maxsize=None)
def run(NS, mode):
    return run_multislice(NS, GAP, N, mode, G, P)


@lru_cache(maxsize=None)
def single():
    return run(1, "sequential")


def S0():
    return single()["per_tr"][0][1][0]


def ratios(r):
    return {k: S / S0() for k, (S, D) in r["per_tr"][0].items()}


# 1. Interleaved: odd slices go first, while their neighbours (even) are untouched,
#    so they are clean. Each even slice then has both neighbours already excited.
#    "Clean" allows 0.2 %: the far sidelobe tails of the odd slices 12 mm away cost
#    about 0.03-0.05 % per earlier odd slice (slice 5 loses 0.10 % after slices 1 and 3).
def test_interleaved_classes():
    rs = ratios(run(5, "interleaved"))
    print("\n  interleaved NS=5, S/S0: " + ", ".join(f"{k}: {v:.5f}" for k, v in rs.items()))
    assert all(abs(rs[k] - 1) < 0.002 for k in (1, 3, 5))
    assert abs(rs[2] / rs[4] - 1) < 0.002
    assert rs[2] < 0.99 and rs[4] < 0.99


def half_losses(r, k):
    """Signal lost relative to the single-slice profile (same position relative to
    the slice centre), summed separately over the +z and -z halves of slice k."""
    z, zk, h = r["z"], r["centres"][k], P['thk'] / 2
    ref = np.interp(z - zk, single()["z"], single()["profiles"][1])
    loss = ref - r["profiles"][k]
    plus = (z - zk > 0) & (z - zk <= h + 1e-12)
    minus = (z - zk < 0) & (z - zk >= -h - 1e-12)
    return loss[plus].sum(), loss[minus].sum()


# 2. Where the damage sits. Sequential: slice 3's only already-excited neighbour is
#    slice 2 at +z, so the +z half loses. Interleaved: slice 2 sits between slices 1
#    and 3, both already excited, so both halves lose.
def test_damage_location():
    lp, lm = half_losses(run(5, "sequential"), 3)
    print(f"\n  sequential slice 3: loss +z half = {lp:.4f}, -z half = {lm:.4f}")
    assert lp > 5 * abs(lm)
    lp2, lm2 = half_losses(run(5, "interleaved"), 2)
    print(f"  interleaved slice 2: loss +z half = {lp2:.4f}, -z half = {lm2:.4f}, "
          f"ratio = {lp2 / lm2:.3f}")
    assert 0.3 < lp2 / lm2 < 3


# 3. The paper's central claim: interleaving gives a higher mean signal (damaged
#    slices have more time to recover) but a larger spread (clean odd vs doubly
#    damaged even slices).
def test_interleaved_vs_sequential():
    s = summarise(run(5, "sequential")["per_tr"][0], S0())
    i = summarise(run(5, "interleaved")["per_tr"][0], S0())
    print(f"\n  NS=5 sequential: mean {s['mean_pct']:.3f} %, SD {s['sd']:.4f}, CV {s['cv_pct']:.3f} %")
    print(f"  NS=5 interleaved: mean {i['mean_pct']:.3f} %, SD {i['sd']:.4f}, CV {i['cv_pct']:.3f} %")
    assert i['mean_pct'] > s['mean_pct']
    assert i['sd'] > s['sd']
