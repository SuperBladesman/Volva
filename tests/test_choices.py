"""Choices made by hand in the reflections table survive a new analysis of the same pattern (#75)."""
from conftest import sample

from volva.pipeline import AnalysisSettings, run_analysis


def _first(profile, **kw):
    return run_analysis(sample(40, seed=3), profile, AnalysisSettings(**kw))


def test_choices_follow_the_peaks(profile):
    res = _first(profile)
    p1, p2 = res.peaks[1], res.peaks[2]
    assert p1.use and p2.use
    # positions a little off, as a re-detection after a settings change gives
    choices = [{"two_theta": p1.two_theta + 0.2 * p1.fit.fwhm, "use": False},
               {"two_theta": p2.two_theta - 0.1 * p2.fit.fwhm, "hkl": "220"}]
    again = _first(profile, peak_choices=choices, prominence_sigma=4.0)
    q1 = min(again.peaks, key=lambda p: abs(p.two_theta - p1.two_theta))
    q2 = min(again.peaks, key=lambda p: abs(p.two_theta - p2.two_theta))
    assert not q1.use and q2.use and q2.hkl == "220"
    assert sum(not p.use for p in again.peaks) == sum(not p.use for p in res.peaks) + 1
    # the kept choices sit at the new positions, so that a third analysis matches them again
    assert {round(c["two_theta"], 4) for c in again.settings.peak_choices} == {round(q1.two_theta, 4),
                                                                              round(q2.two_theta, 4)}
    assert any("Choices made by hand" in line for line in again.log)
    assert not any("matched no fitted peak" in w for w in again.warnings)


def test_a_choice_with_no_peak_is_dropped_with_a_warning(profile):
    res = _first(profile, peak_choices=[{"two_theta": 11.0, "use": False}])
    assert res.settings.peak_choices == []
    assert any("matched no fitted peak" in w and "11.00°" in w for w in res.warnings)
    assert all(p.use for p in res.peaks if p.two_theta > 20)


def test_an_excluded_range_wins_over_a_choice_to_use(profile):
    res = _first(profile)
    p = res.peaks[0]
    lo, hi = p.two_theta - 0.3, p.two_theta + 0.3
    again = _first(profile, excluded_ranges=[[lo, hi]], peak_choices=[{"two_theta": p.two_theta, "use": True}])
    q = min(again.peaks, key=lambda x: abs(x.two_theta - p.two_theta))
    assert not q.use and q.status == "excluded range"
    assert any("overruled" in line for line in again.log)


def _fake(peaks, choices):
    from types import SimpleNamespace as NS
    pk = [NS(two_theta=t, fit=NS(fwhm=w), use=True, hkl="", status="single") for t, w in peaks]
    return NS(settings=AnalysisSettings(peak_choices=choices), log=[], warnings=[], peaks=pk)


def test_choices_are_matched_one_to_one_closest_first():
    from volva.pipeline import _apply_choices
    # 30.00 is closest to 30.03; 30.10 must then take the free peak at 30.20, not be dropped
    res = _fake([(30.03, 0.25), (30.20, 0.25)], [{"two_theta": 30.00, "use": False}, {"two_theta": 30.10, "use": False}])
    _apply_choices(res)
    assert [p.use for p in res.peaks] == [False, False] and not res.warnings
    # two choices for one peak (two earlier peaks now fitted as one): the closer wins, the other is reported
    res = _fake([(30.05, 0.25)], [{"two_theta": 30.00, "hkl": "111"}, {"two_theta": 30.08, "hkl": "200"}])
    _apply_choices(res)
    assert res.peaks[0].hkl == "200" and len(res.settings.peak_choices) == 1
    assert any("closer choice took" in w and "30.00°" in w for w in res.warnings)


def test_choices_from_a_hand_edited_file_are_read_sensibly():
    from volva.pipeline import _apply_choices
    res = _fake([(30.0, 0.25), (40.0, 0.25)], [{"two_theta": None, "use": False}, {"two_theta": "x"},
                                                {"two_theta": "40.0", "use": "false"}])
    _apply_choices(res)
    assert res.peaks[0].use and not res.peaks[1].use and len(res.settings.peak_choices) == 1


def test_a_cif_with_its_cell_corrected_keeps_its_atoms(tmp_path):
    import os
    import pytest
    from volva.cif import CifError, phase_from_spec
    src = open(os.path.join(os.path.dirname(os.path.dirname(__file__)), "validation", "srm1979_ZnO_15nm.cif")).read()
    bad = tmp_path / "ZnO_gamma90.cif"
    bad.write_text(src.replace("_cell_angle_gamma                 120", "_cell_angle_gamma                 90"))
    with pytest.raises(CifError) as e:
        phase_from_spec({"cif": str(bad)})
    assert e.value.cell[5] == 90 and e.value.space_group == "P 63 m c"
    ph = phase_from_spec({"cif": str(bad), "cell": e.value.cell[:5] + [120.0]})
    assert ph.small is not None and ph.cell[5] == 120 and any("entered by hand" in n for n in ph.notes)
