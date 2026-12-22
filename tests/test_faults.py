"""Fault analysis (4.2, #44 ABC stacking and #45 two-layer stacking)."""
import numpy as np
import pytest

import synth
from volva.io import Pattern
from volva.pipeline import AnalysisSettings, run_analysis
from volva.report import methods_text, text_report

P3CELL = [2.89, 2.89, 16.8, 90, 90, 120]
P3 = {"cell": P3CELL, "space_group": "R -3 m", "name": "P3"}
P2CELL = [2.89, 2.89, 11.2, 90, 90, 120]
P2 = {"cell": P2CELL, "space_group": "P 63/m m c", "name": "P2"}
D3 = 1.68 / 3          # nm
D2 = 1.12 / 2


def _p3(profile, B, seed=2, **kw):
    t, y, _ = synth.layered_pattern(P3CELL, "R -3 m", Lc=20, Lab=40, B_rod=B, seed=seed, **kw)
    return run_analysis(Pattern(t, y, path="p3.xy"), profile, AnalysisSettings(phases=[P3], stacking="auto", mc_samples=200))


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
    return run_analysis(Pattern(t, y, path="p2.xy"), profile, AnalysisSettings(phases=[P2], stacking="auto", mc_samples=200))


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
    res = run_analysis(Pattern(t, y, path="p3s.xy"), profile, AnalysisSettings(phases=[P3], stacking="auto", mc_samples=100))
    fr = res.stacking.faults
    assert not fr.assessed and ("unaffected" in fr.reason or "no family fit" in fr.reason)


# ------------------------------------------------------------------ verdicts (#46)
def test_verdicts_follow_the_design_table(profile):
    from volva.report import methods_text, text_report
    r0 = _p3(profile, 0.0)
    assert r0.stacking.faults.verdict_key == "no faulting"
    assert any(f.text.startswith("No faulting resolved") for f in r0.interpretation.findings)
    r2 = _p3(profile, 0.02)
    it = r2.interpretation
    assert r2.stacking.faults.verdict_key == "faulted" and it.verdict.startswith("Faulted")
    assert "Λ_c" in it.headline and "if twins" in it.headline and "if isolated inversions" in it.headline
    assert it.headline_key == "" and it.headline_method == "family fit"
    assert "Fault analysis: Faulted" in text_report(r2)
    m = methods_text(r2)
    assert "ellipsoid of revolution about c" in m and "Warren, 1969" in m


def test_no_control_line_gives_not_separated(profile):
    # weaken the control lines 113, 116 and 119 and every |hk| = 2 line to nothing: with one |hk| left,
    # faults and an a-c cross strain broaden the lines in the same proportion and cannot be separated
    w = {(1, 1, 3): 1e-6, (1, 1, 6): 1e-6, (1, 1, 9): 1e-6, (-1, -1, 3): 1e-6}
    for l in range(-12, 13):
        for hk in ((2, 0), (0, 2), (-2, 0), (0, -2), (2, -2), (-2, 2)):
            w[(hk[0], hk[1], l)] = 1e-6
    # B_rod = 0.04 (d B_rod 0.022) is above the ABC detection limit, which applies without control lines
    t, y, _ = synth.layered_pattern(P3CELL, "R -3 m", Lc=20, Lab=40, B_rod=0.04, seed=2, weights=w)
    res = run_analysis(Pattern(t, y, path="p3.xy"), profile, AnalysisSettings(phases=[P3], stacking="auto", mc_samples=200))
    fr = res.stacking.faults
    assert fr.control["status"] == "none"
    assert not fr.joint.get("separates")
    assert fr.verdict_key == "not separated" and res.interpretation.verdict_level == "warning"
    assert "≤" in res.interpretation.headline
    # #71: 110 is the only in-plane line and no control line tests it, so the bounds are not offered as bounds
    assert fr.inplane_untested == ["110"] and any("110" in c and "smaller L_ab" in c for c in fr.cautions)
    assert "if 110 is broadened by size alone" in res.interpretation.headline
    assert "conditional" in res.interpretation.verdict


def test_joint_fit_separates_faults_without_a_control_line(profile):
    """#59: with no control line, the |hk| = 2 lines still separate faults from an a-c cross strain."""
    w = {(1, 1, 3): 1e-6, (1, 1, 6): 1e-6, (1, 1, 9): 1e-6, (-1, -1, 3): 1e-6}
    t, y, _ = synth.layered_pattern(P3CELL, "R -3 m", Lc=20, Lab=40, B_rod=0.04, seed=2, weights=w)
    res = run_analysis(Pattern(t, y, path="p3.xy"), profile, AnalysisSettings(phases=[P3], stacking="auto", mc_samples=200))
    fr = res.stacking.faults
    assert fr.control["status"] == "none"
    assert fr.joint.get("separates") and fr.joint.get("used")
    assert fr.verdict_key == "faulted"
    # #71: only 110 sets the in-plane size, so the probabilities hold only if it is broadened by size alone
    assert fr.inplane_untested == ["110"] and "if 110 is broadened by size alone" in res.interpretation.headline
    assert abs(fr.B_rod - 0.04) < 3 * fr.B_rod_err + 0.004


def test_spacing_disorder_is_not_explained(profile):
    # broaden the 00l lines with l (a spread of layer spacings): the unaffected test must fail
    t, y, truth = synth.layered_pattern(P3CELL, "R -3 m", Lc=20, Lab=40, B_rod=0.02, seed=2, spacing_spread=0.004)
    res = run_analysis(Pattern(t, y, path="p3.xy"), profile, AnalysisSettings(phases=[P3], stacking="auto", mc_samples=200))
    assert res.stacking.faults.verdict_key == "not explained"
    assert res.interpretation.verdict.startswith("hkl-dependent broadening")


def test_cross_strain_with_a_weak_control_line_is_never_called_faulted(profile):
    """Review finding: an unfaulted sample with a-c cross strain must not be 'Faulted' when 116 is weak."""
    # cross strain equal to 0.03 nm^-1 x F on the |hk| = 1 lines, Stephens's form elsewhere; 116 weakened
    cross = 0.03 / (np.sqrt(4 / 3) / 0.289)
    for wt, seed in ((0.3, 2), (0.3, 5), (0.12, 2), (0.12, 5)):
        t, y, _ = synth.layered_pattern(P3CELL, "R -3 m", Lc=20, Lab=40, B_rod=0.0, seed=seed,
                                        weights={(1, 1, 6): wt}, cross=cross)
        res = run_analysis(Pattern(t, y, path="cross.xy"), profile, AnalysisSettings(phases=[P3], stacking="auto", mc_samples=200))
        assert res.stacking.faults.verdict_key != "faulted", seed


def test_merging_lines_are_a_caution_not_a_hand_over():
    from volva import stacking as S
    from volva.faults import _merge_check
    st = S.StackingResult(model=S.ABC, phase="P3", a_nm=0.289, c_nm=1.68, layer_nm=0.56, size_label="L_vol", K=1.0)
    st.L_c, st.L_ab, st.B_rod = 20.0, 40.0, {S.FAFFECTED: 0.5}
    # three affected lines 0.05 degrees apart: at B_rod = 0.5 nm^-1 they are far wider than their gaps
    st.all_lines = [((1, 0, l), 36.0 + 0.05 * i, S.FAFFECTED, 0.5, 60.0, 4.0) for i, l in enumerate((1, 4, 7))]
    assert "merge" in _merge_check(st, 0.15406)
    st.B_rod = {S.FAFFECTED: 0.0}
    st.all_lines = [((1, 0, l), 20.0 + 10 * i, S.FAFFECTED, 0.5, 60.0, 4.0) for i, l in enumerate((1, 4, 7))]
    assert _merge_check(st, 0.15406) == ""


def test_a_small_abc_fault_term_without_agreeing_controls_is_below_the_detection_limit(profile):
    """The floor from the validation grid (#65): d B_rod < FAULT_DETECTION_DB_ABC is not faulting unless
    the control lines agree with the fault-free model."""
    from volva import constants as C
    from volva.faults import apply_verdict
    res = _p3(profile, 0.02)
    st, fr = res.stacking, res.stacking.faults
    assert st.layer_nm * fr.B_rod < C.FAULT_DETECTION_DB_ABC and fr.control["status"] == "agree" and fr.resolved
    # the same fault term with no control line to check the size model is not reported as faulting
    from volva.faults import analyse
    for r in st.lines:
        if r.family == "control":
            r.used = False
    fr2 = analyse(st, {p.hkl: p for p in res.peaks}, res.wavelength["ka1"])
    assert fr2.control["status"] == "none" and fr2.below_floor and not fr2.resolved
    st.faults = fr2
    apply_verdict(res)
    assert fr2.verdict_key == "no faulting"
    assert any("detection limit" in f.text for f in res.interpretation.findings)


def test_an_adopted_joint_fit_is_the_family_model(profile):
    """After the joint fit is adopted, predict() and the stored chi2 include the cross-strain term."""
    from volva.stacking import line_sigma
    t, y, _ = synth.layered_pattern(P3CELL, "R -3 m", Lc=20, Lab=40, B_rod=0.04, seed=2, cross=0.0075)
    res = run_analysis(Pattern(t, y, path="p3.xy"), profile, AnalysisSettings(phases=[P3], stacking="auto", mc_samples=200))
    st, fr = res.stacking, res.stacking.faults
    assert fr.joint.get("used") and st.cross_in_fit and fr.verdict_key == "faulted"
    chi2 = sum(((r.beta_L - st.predict(r)) / line_sigma(r)) ** 2 for r in st.lines if r.in_fit)
    assert chi2 == pytest.approx(st.chi2, rel=1e-9)
    # the families table is made after the joint fit, so its sizes are the adopted ones
    hk0 = next(f for f in st.families if f.family == "hk0")
    assert hk0.size_nm == st.L_ab
    from volva.report import methods_text
    assert "cross-strain term" in methods_text(res)


def test_a_separation_resting_on_one_control_line_is_not_adopted(profile):
    """Review of #67: one mis-measured control line must not decide the joint fit."""
    t, y, _ = synth.layered_pattern(P3CELL, "R -3 m", Lc=20, Lab=40, B_rod=0.02, seed=5, cross=0.0075)
    res = run_analysis(Pattern(t, y, path="p3.xy"), profile, AnalysisSettings(phases=[P3], stacking="auto", mc_samples=200))
    fr = res.stacking.faults
    assert fr.joint.get("fragile") == ["116"] and not fr.joint.get("separates")
    assert fr.verdict_key != "faulted"


def test_control_lines_of_the_same_in_plane_spacing_do_not_test_the_in_plane_size(profile):
    """#71: 110 and 116 share one in-plane spacing, so an in-plane strain and L_ab scale alike across them."""
    st = _p3(profile, 0.02).stacking
    fr = st.faults
    assert fr.control["status"] == "agree" and fr.inplane_untested == ["110"] and fr.inplane_controls
    spacing = {r.label: r.hkl[0] ** 2 + r.hkl[0] * r.hkl[1] + r.hkl[1] ** 2 for r in st.lines}
    assert {spacing[lab] for lab in fr.inplane_untested + fr.inplane_controls} == {3}
    assert any("test" in c and "only weakly" in c for c in fr.cautions)


def test_a_second_in_plane_spacing_tests_the_in_plane_size(profile):
    """#71: with 300 beside 110 (a ZnO-like cell scanned to 140°) the in-plane size is tested: no caution."""
    cell = [3.25, 3.25, 5.21, 90, 90, 120]
    t, y, _ = synth.layered_pattern(cell, "P 63/m m c", Lc=20, Lab=40, B_rod={"even": 0.02, "odd": 0.01}, seed=2,
                                    tt=np.arange(10, 140, 0.02), fault_families="two-layer")
    res = run_analysis(Pattern(t, y, path="p2.xy"), profile,
                       AnalysisSettings(phases=[{"cell": cell, "space_group": "P 63/m m c", "name": "L"}],
                                        stacking="auto", mc_samples=200))
    fr = res.stacking.faults
    assert {"110", "300"} <= {r.label for r in res.stacking.lines if r.in_fit}
    assert fr.inplane_untested == [] and not any("in-plane size rests" in c for c in fr.cautions)


def test_a_cross_strain_found_by_the_joint_fit_overturns_an_agreeing_control_line(profile):
    """Half faults, half cross strain: 116 is within 2σ of the fault-free model, but every line together shows the
    cross strain. Taking 116's word would quote faults 2.5 times too strong (B_rod 0.051 for 0.020)."""
    t, y, _ = synth.layered_pattern(P3CELL, "R -3 m", Lc=20, Lab=40, B_rod=0.02, seed=138, cross=0.0075)
    res = run_analysis(Pattern(t, y, path="p3.xy"), profile,
                       AnalysisSettings(phases=[P3], stacking="auto", mc_samples=200))
    fr = res.stacking.faults
    assert abs(dict(fr.control["lines"])["116"]) < 2 and fr.control["status"] == "overturned"
    assert "a joint fit finds a cross strain" in fr.control["note"]
    assert fr.verdict_key == "not separated"
    text = text_report(res)
    assert "finds a cross strain as well" in res.interpretation.headline and "broadened too" not in text
    assert "resolved an a–c cross strain" in methods_text(res)
    assert "finds a cross strain as well" in res.interpretation.headline and "broadened too" not in text_report(res)
    assert "cross strain" in methods_text(res)
