"""
4.2 must not change any 4.1.3 result for an analysis without a cell or CIF.

tests/data/regression_4_1_3.json holds what 4.1.3 reported for the shipped examples,
written by tests/regression_snapshot.py on main at d7eb0b6 before any 4.2 change.
"""
import json
import math
import os
import re

import regression_snapshot as rs

import pytest
from volva.instrument import InstrumentProfile
from volva.io import load_pattern
from volva.pipeline import AnalysisSettings, run_analysis
from volva.report import session_dict

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "regression_4_1_3.json")
EX = rs.EX


def _normal(d):
    return json.loads(json.dumps(d, sort_keys=True, ensure_ascii=False))


# The snapshot was written on one machine; numpy, scipy and lmfit on another platform give the same
# results to within rounding, not bit for bit, and a poorly determined fit parameter (a peak's skew
# near zero) can differ by a few parts in 10^7 of its range. So numbers are compared to 1 part in 10^4
# (or 10^-6 absolute, for values near zero), and numbers printed in text to one unit in their last printed
# place; everything else must match exactly. File checksums are left out of the text, because git
# on Windows checks the examples out with CRLF line endings, which changes their SHA-256.
REL, ABS = 1e-4, 1e-6
_NUM = re.compile(r"[-+]?\d+(?:\.(\d+))?(?:[eE][-+]?\d+)?")
_SHA = re.compile(r"SHA-256 [0-9a-f]+")


def _num_close(a, b):
    return math.isclose(a, b, rel_tol=REL, abs_tol=ABS)


def _text_close(a: str, b: str) -> bool:
    a, b = _SHA.sub("SHA-256", a), _SHA.sub("SHA-256", b)
    if a == b:
        return True
    if _NUM.sub("#", a) != _NUM.sub("#", b):
        return False
    for ma, mb in zip(_NUM.finditer(a), _NUM.finditer(b)):
        x, y = float(ma.group(0)), float(mb.group(0))
        places = max(len(ma.group(1) or ""), len(mb.group(1) or ""))
        if "e" in ma.group(0).lower() or "e" in mb.group(0).lower():
            ok = _num_close(x, y) or math.isclose(x, y, rel_tol=1e-3)
        else:
            ok = abs(x - y) <= 1.01 * 10 ** (-places) or _num_close(x, y)
        if not ok:
            return False
    return True


def close(a, b, path="") -> str:
    """'' if a and b agree as described above, else where they first differ."""
    if isinstance(a, dict) and isinstance(b, dict):
        if a.keys() != b.keys():
            return f"{path}: keys {sorted(set(a) ^ set(b))}"
        for k in a:
            d = close(a[k], b[k], f"{path}/{k}")
            if d:
                return d
        return ""
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            return f"{path}: length {len(a)} != {len(b)}"
        for i, (x, y) in enumerate(zip(a, b)):
            d = close(x, y, f"{path}[{i}]")
            if d:
                return d
        return ""
    if isinstance(a, bool) or isinstance(b, bool) or a is None or b is None:
        return "" if a == b else f"{path}: {a!r} != {b!r}"
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        return "" if _num_close(a, b) else f"{path}: {a!r} != {b!r}"
    if isinstance(a, str) and isinstance(b, str):
        return "" if _text_close(a, b) else f"{path}: {a[:120]!r} != {b[:120]!r}"
    return "" if a == b else f"{path}: {a!r} != {b!r}"


def test_the_comparison_is_strict_where_it_should_be():
    assert close({"x": 1.0, "s": "L = 33.9 nm"}, {"x": 1.0 + 1e-9, "s": "L = 34.0 nm"}) == ""
    assert close({"s": "L = 33.9 nm"}, {"s": "L = 34.1 nm"})
    assert close({"x": 1.0}, {"x": 1.001})
    assert close({"x": 0.004}, {"x": 0.004005})
    assert close({"s": "strain resolved"}, {"s": "strain not resolved"})


# Wording changed since 4.1.3 without changing a number (4.2.1: say each thing once, and plainly). Each pair
# rewrites the 4.1.3 text before the comparison, so every number is still checked against what 4.1.3 wrote.
REWORDED = [
    (re.compile(r"Völva VERSION — crystallite"), "Völva VERSION: crystallite"),
    (re.compile(r": size and strain both contribute\."),
     ": size broadening alone can give this, as can size and strain together, so the shape does not separate them."),
    (re.compile(r"tan²θ \+ -(\d)"), r"tan²θ − \1"),
    (re.compile(r"tanθ \+ -(\d)"), r"tanθ − \1"),
]


def _reword(x):
    if isinstance(x, str):
        for pat, rep in REWORDED:
            x = pat.sub(rep, x)
        return x
    if isinstance(x, list):
        return [_reword(v) for v in x]
    if isinstance(x, dict):
        return {k: _reword(v) for k, v in x.items()}
    return x


@pytest.fixture(autouse=True)
def _peak_uncertainties_as_in_4_1_3(monkeypatch):
    """4.3.2 corrected the peak fits' uncertainties, which enter most later numbers. With the old formula put back,
    everything else must still be as 4.1.3 wrote it."""
    monkeypatch.setattr("volva.peaks.UNIFORM_NOISE", True)


def test_no_cell_gives_the_4_1_3_numbers():
    """Session record, peaks and summary CSVs, methods text and text report, as 4.1.3 wrote them."""
    with open(DATA, encoding="utf-8") as f:
        want = _reword(json.load(f))
    got = _normal(rs.snapshot())
    assert got.keys() == want.keys()
    for name in got:                       # added to the session file in 4.3.1; 4.1.3 had neither
        assert {got[name]["session"].pop(k, None) for k in ("verdict", "verdict_level")} != {None}
    for name in want:
        for part in want[name]:
            d = close(got[name][part], want[name][part])
            assert not d, f"{name}: the {part} differs from 4.1.3 at {d}"


def test_a_cell_for_a_phase_without_stacking_model_changes_only_labels():
    """CeO2 indexed against its own cell: every peak is single and used, and every number stays as in 4.1.3."""
    prof = InstrumentProfile.load(os.path.join(EX, "SYNTHETIC_LaB6_profile.json"))
    name = rs.SAMPLES[0]
    s = AnalysisSettings(phases=[{"cell": [5.411] * 3 + [90] * 3, "space_group": "Fm-3m", "name": "CeO2"}])
    res = run_analysis(load_pattern(os.path.join(EX, name)), prof, s)
    assert all(p.status == "single" and p.use for p in res.peaks)
    got = _normal({k: v for k, v in session_dict(res).items() if k not in rs.VOLATILE + ("indexing",)})
    with open(DATA, encoding="utf-8") as f:
        want = _reword(json.load(f))[name]["session"]
    label_keys = {"hkl", "phase", "status", "two_theta_calc", "components", "index_note"}
    strip = lambda peaks: [{k: v for k, v in p.items() if k not in label_keys} for p in peaks]  # noqa: E731
    assert not close(strip(got["peaks"]), strip(want["peaks"]))
    for m in (got["methods"], want["methods"]):           # per-reflection rows carry the hkl label too
        for r in m.values():
            r["per_peak"] = strip(r.get("per_peak") or [])
    assert not close(got["methods"], want["methods"])
    assert not close(got["headline"], want["headline"])
    assert not close([f for f in got["findings"] if f["topic"] != "Indexing"], want["findings"])
