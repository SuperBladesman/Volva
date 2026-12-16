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
