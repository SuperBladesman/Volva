"""Fault analysis (4.2, #44 ABC stacking and #45 two-layer stacking)."""
import numpy as np
import pytest

import synth
from volva.io import Pattern
from volva.pipeline import AnalysisSettings, run_analysis

P3CELL = [2.89, 2.89, 16.8, 90, 90, 120]
P3 = {"cell": P3CELL, "space_group": "R -3 m", "name": "P3"}
P2CELL = [2.89, 2.89, 11.2, 90, 90, 120]
P2 = {"cell": P2CELL, "space_group": "P 63/m m c", "name": "P2"}
D3 = 1.68 / 3          # nm
D2 = 1.12 / 2


def _p3(profile, B, seed=2, **kw):
    t, y, _ = synth.layered_pattern(P3CELL, "R -3 m", Lc=20, Lab=40, B_rod=B, seed=seed, **kw)
    return run_analysis(Pattern(t, y, path="p3.xy"), profile, AnalysisSettings(phases=[P3], mc_samples=200))


def test_unfaulted_p3_is_not_called_faulted(profile):
    fr = _p3(profile, 0.0).stacking.faults
    assert fr.assessed and not fr.resolved and not fr.handover
    assert fr.control["status"] == "agree"
    assert fr.projection["passed"] and fr.unaffected["passed"]


def test_faulted_p3_gives_coherence_length_and_both_probabilities(profile):
    fr = _p3(profile, 0.02).stacking.faults
    assert fr.resolved and fr.control["status"] == "agree" and fr.projection["passed"]
    assert fr.Lambda_c == pytest.approx(50, rel=0.15)
    tw, inv = fr.prob("twin"), fr.prob("inversion")
    assert tw.method == inv.method == "first-order"
    assert tw.value == pytest.approx(2 * D3 * 0.02, rel=0.15)
    assert inv.value == pytest.approx(tw.value / 1.5, rel=1e-6)
    assert fr.shift["status"] == "inconclusive"


def test_above_the_first_order_range_the_calibration_is_used(profile):
    fr = _p3(profile, 0.06).stacking.faults
    tw = fr.prob("twin")
    assert fr.resolved and tw.method.startswith("calibrated")
    # the calibrated twin probability is below the first-order one (first order overestimates)
    assert tw.value < 2 * D3 * fr.B_rod


def test_shift_test_sees_opposite_shifts(profile):
    fr = _p3(profile, 0.02, shifts={1: 0.12, 2: -0.12}).stacking.faults
    assert fr.shift["status"] == "isolated inversions favoured"
    assert fr.shift["mean_l1"] > 0 > fr.shift["mean_l2"]


def _p2(profile, B):
    t, y, _ = synth.layered_pattern(P2CELL, "P 63/m m c", Lc=20, Lab=40, B_rod=B, seed=3, fault_families="two-layer")
    return run_analysis(Pattern(t, y, path="p2.xy"), profile, AnalysisSettings(phases=[P2], mc_samples=200))


def test_parity_test_finds_persistent_faults(profile):
    p = 0.03
    fr = _p2(profile, {"even": 1.5 * p / (2 * D2), "odd": 0.5 * p / (2 * D2)}).stacking.faults
    assert fr.parity["status"] == "persistent faults present"
    assert fr.prob("persistent").value == pytest.approx(p, abs=0.012)
    assert fr.prob("isolated").value < 0.012


def test_isolated_faults_leave_no_parity_difference(profile):
    p = 0.03
    fr = _p2(profile, {"even": 1.5 * p / (2 * D2), "odd": 1.5 * p / (2 * D2)}).stacking.faults
    assert fr.parity["status"] == "no parity difference" and fr.resolved
    assert fr.prob("isolated").value == pytest.approx(p, abs=0.01)


def test_too_few_lines_are_not_assessed(profile):
    t, y, _ = synth.layered_pattern(P3CELL, "R -3 m", Lc=20, Lab=40, B_rod=0.02, seed=2,
                                    tt=np.arange(10, 40, 0.02))
    res = run_analysis(Pattern(t, y, path="p3s.xy"), profile, AnalysisSettings(phases=[P3], mc_samples=100))
    fr = res.stacking.faults
    assert not fr.assessed and ("unaffected" in fr.reason or "no family fit" in fr.reason)
