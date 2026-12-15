"""Guided fitting (4.2, #42): lines that detection misses are fitted at their calculated positions."""
import numpy as np
import pytest

import synth
from volva.io import Pattern
from volva.pipeline import AnalysisSettings, run_analysis
from volva.report import methods_text, session_dict

CEO2 = {"cell": [5.4113] * 3 + [90] * 3, "space_group": "F m -3 m", "name": "CeO2"}


@pytest.fixture(scope="module")
def weak_331():
    """CeO2 with 331 at 2.5 % of its proper intensity and 420 left out of the pattern altogether."""
    rr = [(p, m * (0.025 if abs(p - 76.70) < 0.3 else 1.0)) for p, m in synth.CEO2() if abs(p - 79.07) > 0.3]
    t, y, _ = synth.pattern(rr, D_nm=30, seed=3, tt=np.arange(20, 100, 0.02))
    return Pattern(t, y, path="ceo2_weak331.xy")


def _near(res, tt, tol=0.2):
    return [p for p in res.peaks if abs(p.two_theta - tt) < tol]


def test_detection_alone_misses_the_weak_line(weak_331):
    res = run_analysis(weak_331, None, AnalysisSettings(phases=[CEO2], guided=False, mc_samples=100))
    assert not _near(res, 76.70)
    assert res.guided == []


def test_guided_fit_finds_it_and_it_is_used(weak_331):
    res = run_analysis(weak_331, None, AnalysisSettings(phases=[CEO2], mc_samples=100))
    (p,) = _near(res, 76.70)
    assert "guided" in p.fit.flags and p.status == "single" and p.hkl == "331" and p.use
    a331 = [a for a in res.guided if a.hkl == "331"][0]
    assert a331.accepted and a331.area_sigma >= 3
    assert abs(p.two_theta - p.two_theta_calc) < 0.25 * p.fit.fwhm


def test_an_absent_line_is_not_detected_and_never_given_a_breadth(weak_331):
    res = run_analysis(weak_331, None, AnalysisSettings(phases=[CEO2], mc_samples=100))
    a420 = [a for a in res.guided if a.hkl == "420"][0]
    assert not a420.accepted and a420.note.startswith("not detected")
    assert not _near(res, 79.07)


def test_guided_lines_are_reported(weak_331):
    res = run_analysis(weak_331, None, AnalysisSettings(phases=[CEO2], mc_samples=100))
    m = methods_text(res)
    assert "fitted at their calculated positions" in m and "331 accepted" in m and "420 not detected" in m
    g = session_dict(res)["indexing"]["guided"]
    assert {d["hkl"] for d in g} == {"331", "420"}
    assert any(f.topic == "Guided fitting" for f in res.interpretation.findings)


def test_lines_close_to_another_line_are_not_tried():
    from volva.guided import GuidedAttempt  # noqa: F401  (the record type is public)
    # Two phases with lines 0.05° apart: a guided fit there would be a composite, so it is not tried.
    rr = [(p, m) for p, m in synth.CEO2() if abs(p - 76.70) > 0.3]
    t, y, _ = synth.pattern(rr, D_nm=30, seed=1, tt=np.arange(20, 100, 0.02))
    other = {"cell": [5.4113 * (1 + 0.0006)] * 3 + [90] * 3, "space_group": "F m -3 m", "name": "Twin"}
    res = run_analysis(Pattern(t, y, path="c.xy"), None,
                       AnalysisSettings(phases=[CEO2, other], mc_samples=100))
    a = [a for a in res.guided if a.hkl == "331"]
    assert a and not a[0].accepted and a[0].note.startswith("not tried")
