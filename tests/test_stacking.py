"""Families and the family fit for layered structures (4.2, #43)."""
import os

import numpy as np
import pytest

import synth
from volva.io import Pattern
from volva.pipeline import AnalysisSettings, run_analysis
from volva import stacking as S

CELL = [2.89, 2.89, 16.8, 90, 90, 120]
P3 = {"cell": CELL, "space_group": "R -3 m", "name": "P3"}


def _run(profile, B_rod, seed=2, **kw):
    t, y, truth = synth.layered_pattern(CELL, "R -3 m", Lc=20, Lab=40, B_rod=B_rod, seed=seed)
    res = run_analysis(Pattern(t, y, path="p3.xy"), profile, AnalysisSettings(phases=[P3], stacking="auto", mc_samples=300, **kw))
    return res, truth


def test_classification_abc():
    assert S.classify((0, 0, 3), S.ABC) == S.F00L
    assert S.classify((1, 1, 0), S.ABC) == S.FHK0
    assert S.classify((1, 1, 6), S.ABC) == S.FCONTROL
    assert S.classify((0, 1, 5), S.ABC) == S.FAFFECTED
    assert S.classify((1, 0, 1), S.ABC) == S.FL1
    assert S.classify((2, 0, 2), S.ABC) == S.FAFFECTED


def test_classification_two_layer():
    assert S.classify((1, 0, 2), S.TWO_LAYER) == S.FEVEN
    assert S.classify((1, 0, 1), S.TWO_LAYER) == S.FODD
    assert S.classify((1, 0, 0), S.TWO_LAYER) == S.FHK0T      # second-order fault tail (#62)
    assert S.classify((1, 1, 0), S.TWO_LAYER) == S.FHK0
    assert S.classify((1, 1, 2), S.TWO_LAYER) == S.FCONTROL


def test_geometry_fault_factor():
    ds, F, phi = S.geometry((0, 0, 3), 0.289, 1.68)
    assert F == pytest.approx(1.0) and phi == pytest.approx(0.0)
    ds, F, phi = S.geometry((1, 1, 0), 0.289, 1.68)
    assert F == pytest.approx(0.0) and phi == pytest.approx(90.0) and ds == pytest.approx(2 / 0.289)
    # 015: F = |l| / (c d*)
    ds, F, _ = S.geometry((0, 1, 5), 0.289, 1.68)
    assert F == pytest.approx((5 / 1.68) / ds)


def test_rhombohedral_axes_are_converted():
    # corundum-like rhombohedral cell of the hexagonal a = 2.89, c = 16.8
    a_h, c_h = 2.89, 16.8
    a_r = np.sqrt(3 * a_h ** 2 + c_h ** 2) / 3
    al = np.degrees(np.arccos((2 * c_h ** 2 - 3 * a_h ** 2) / (2 * c_h ** 2 + 6 * a_h ** 2)))
    a2, c2 = S.hexagonal_cell([a_r, a_r, a_r, al, al, al])
    assert a2 == pytest.approx(a_h, rel=1e-6) and c2 == pytest.approx(c_h, rel=1e-6)
    assert S.hexagonal_hkl((1, 1, 1), [a_r, a_r, a_r, al, al, al]) == (0, 0, 3)


def test_stacking_model_from_space_group(profile):
    res, _ = _run(profile, 0.0)
    assert res.stacking is not None and res.stacking.model == S.ABC
    res2 = run_analysis(res.pattern, profile, AnalysisSettings(phases=[P3], stacking="none", mc_samples=100))
    assert res2.stacking is None


def test_family_fit_recovers_sizes_without_faults(profile):
    res, _ = _run(profile, 0.0)
    st = res.stacking
    assert st.fit_ok and not st.isotropic
    assert st.L_c == pytest.approx(20, rel=0.08)
    assert st.L_ab == pytest.approx(40, rel=0.12)
    b, e = st.B_rod[S.FAFFECTED], st.B_rod_err[S.FAFFECTED]
    assert b < 2 * e + 2e-3


def test_family_fit_recovers_the_rod_breadth(profile):
    res, _ = _run(profile, 0.02)
    st = res.stacking
    assert st.B_rod[S.FAFFECTED] == pytest.approx(0.02, rel=0.15)
    assert st.B_rod[S.FAFFECTED] > 5 * st.B_rod_err[S.FAFFECTED]
    assert st.L_c == pytest.approx(20, rel=0.08)
    fams = {f.family for f in st.families}
    assert {S.F00L, S.FHK0, S.FAFFECTED} <= fams
    # the l = 1 lines are reported, never fitted; control lines are not in the fit when hk0 is available
    assert all(not r.in_fit for r in st.lines if r.family in (S.FL1, S.FCONTROL))


def test_outputs(profile, tmp_path):
    from volva.report import session_dict, text_report, write_bundle
    res, _ = _run(profile, 0.02)
    assert "STACKING AND REFLECTION FAMILIES" in text_report(res)
    d = session_dict(res)
    assert d["stacking"]["model"] == "ABC" and d["stacking"]["lines"]
    paths = write_bundle(res, str(tmp_path), base="p3", figures=True, dpi=40)
    names = {os.path.basename(p) for p in paths}
    assert "p3_families.csv" in names and "p3_faults.png" in names
    txt = open(tmp_path / "p3_peaks.csv", encoding="utf-8").read()
    assert "fault_factor_F" in txt


def test_a_forced_model_on_a_cubic_cell_is_refused(profile):
    res = run_analysis(_run(profile, 0.0)[0].pattern, profile, AnalysisSettings(
        phases=[{"cell": [5.4113] * 3 + [90] * 3, "space_group": "F m -3 m", "name": "CeO2"}], stacking="abc",
        mc_samples=100))
    assert res.stacking is None and any("neither a hexagonal nor a rhombohedral" in w for w in res.warnings)


def test_stacking_is_opt_in_with_a_suggestion(profile):
    """#61: with a layered space group and no stacking setting, no fault analysis, but the log offers it."""
    t, y, _ = synth.layered_pattern(CELL, "R -3 m", Lc=20, Lab=40, B_rod=0.0, seed=2)
    res = run_analysis(Pattern(t, y, path="p3.xy"), profile, AnalysisSettings(phases=[P3], mc_samples=100))
    assert res.stacking is None
    assert any("--stacking auto" in line for line in res.log)


# ------------------------------------------------------------------ review of #67
def test_a_narrow_line_keeps_its_own_error_in_the_excess():
    """A line narrower than the model has a negative excess whose spread still follows its breadth."""
    base, rho = 0.05, 0.1
    g = S.gaussian_share(rho)
    obs = 0.92 * base
    ex = S.lorentzian_increment(obs, base, rho, g)
    h = 1e-6
    deriv = (S.lorentzian_increment(obs + h, base, rho, g) - ex) / h
    assert ex < 0 and np.isfinite(ex)
    assert deriv > 1.0                       # d(excess)/d(obs) stays finite and positive
    assert float(S.add_lorentzian(base, ex, rho, g)) == pytest.approx(obs, rel=1e-9)


def test_cylinder_is_right_beyond_its_table():
    # a rod far longer than wide: in-plane <L>vol is L_ab, so the size term at 90 degrees is v, also at u = 0
    for u in (1e-3, 1e-6, 0.0):
        assert S.size_term(S.CYLINDER, 90.0, u, 0.1) == pytest.approx(0.1, rel=1e-3)
    # a thin slab: chords end on its faces, 1/<L>vol = u cos(phi)
    assert S.size_term(S.CYLINDER, 60.0, 1.0, 1e-5) == pytest.approx(0.5, rel=1e-3)
    # inside the table it agrees with the chord-length integral
    for h, phi in ((0.0123, 89.25), (0.9, 43.25), (93.0, 0.25), (870.0, 30.0)):
        v = 3 * np.pi * h / 8
        assert S.size_term(S.CYLINDER, phi, 1.0, v) == pytest.approx(1 / S._cyl_lvol(np.radians(phi), h), rel=2e-3)


def test_the_stored_cylinder_table_matches_a_fresh_build():
    stored = np.load(S.CYL_TABLE_FILE)
    lh, psi = S._CYL_LH, S._CYL_PSI
    for i, j in ((0, 10), (40, 45), (80, 88), (20, 70)):
        h = np.exp(lh[i])
        phi = np.degrees(np.arctan(np.tan(np.radians(psi[j])) / (3 * np.pi * h / 8)))
        assert np.log(S._cyl_lvol(np.radians(phi), h) * S._cyl_limit(h, phi)) == pytest.approx(stored[i, j],
                                                                                                  abs=1e-9)


def test_the_ellipsoid_is_kept_unless_the_cylinder_is_clearly_better(profile):
    res, _ = _run(profile, 0.02)
    st = res.stacking
    d = st.shape_aic[S.ELLIPSOID] - st.shape_aic[S.CYLINDER]
    assert (st.shape == S.CYLINDER) == (d > 2.0)
    assert any("Crystallite shape" in n for n in st.notes)


def test_tail_hk0_lines_keep_the_control_lines_out_of_the_fit():
    """With 100 and 200 (h − k ≠ 3n) but no 110, the controls still test the fit (review finding 3)."""
    st = S.StackingResult(model=S.TWO_LAYER, phase="P2", a_nm=0.289, c_nm=1.12, layer_nm=0.56, size_label="L_vol",
                          K=1.0, breadth="total sample breadths")
    for hkl in ((1, 0, 0), (2, 0, 0), (0, 0, 2), (0, 0, 4), (1, 0, 1), (1, 0, 2), (1, 0, 3), (1, 0, 4), (1, 1, 2)):
        ds, F, phi = S.geometry(hkl, 0.289, 1.12)
        L = 1 / 20 if hkl[:2] == (0, 0) else 1 / 40
        st.lines.append(S.LineRecord(two_theta=0, hkl=hkl, label="".join(map(str, hkl)), family=S.classify(hkl, S.TWO_LAYER),
                                     F=F, phi_deg=phi, dstar=ds, used=True, beta_L=L, beta_L_err=0.001,
                                     beta_s=L, snr=50))
    assert {r.family for r in st.lines} >= {S.FHK0T, S.FCONTROL}

    class _Pk:
        mc, theta, d_nm = {}, 0.3, 0.25
    S.family_fit(st, {r.label: _Pk for r in st.lines}, 5)
    assert not st.controls_in_fit
    assert not any(r.in_fit for r in st.lines if r.family == S.FCONTROL)
