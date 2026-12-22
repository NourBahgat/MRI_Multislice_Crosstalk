"""Tests for src/metrics.py helpers. Run: .venv/Scripts/python.exe -m pytest -v -s tests"""
import numpy as np

from src.metrics import improvement, two_level_sd


# The paper's own numbers: +-3pi sequential NS = 13 vs +-2pi, relative to each S0.
def test_improvement_paper_example():
    v = improvement(749.48 / 779.92, 696.00 / 771.08)
    print(f"\n  improvement = {v:.3f} (paper reports 5.83)")
    assert abs(v - 5.83) < 0.01


# Two-level SD formula equals numpy's sample SD of the explicit set.
def test_two_level_sd():
    x = np.array([100.0] * 7 + [93.0] * 6)
    assert abs(two_level_sd(100, 93, 7, 6) - x.std(ddof=1)) < 1e-12
