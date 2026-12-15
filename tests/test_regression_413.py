"""
4.2 must not change any 4.1.3 result for an analysis without a cell or CIF.

tests/data/regression_4_1_3.json holds what 4.1.3 reported for the shipped examples,
written by tests/regression_snapshot.py on main at d7eb0b6 before any 4.2 change.
"""
import json
import os

import regression_snapshot as rs

from volva.instrument import InstrumentProfile
from volva.io import load_pattern
from volva.pipeline import AnalysisSettings, run_analysis
from volva.report import session_dict

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "regression_4_1_3.json")
EX = rs.EX


def _normal(d):
    return json.loads(json.dumps(d, sort_keys=True, ensure_ascii=False))


def test_no_cell_gives_the_4_1_3_numbers():
    """Session record, peaks and summary CSVs, methods text and text report, as 4.1.3 wrote them."""
    with open(DATA, encoding="utf-8") as f:
        want = json.load(f)
    got = _normal(rs.snapshot())
    assert got.keys() == want.keys()
    for name in want:
        for part in want[name]:
            assert got[name][part] == want[name][part], f"{name}: the {part} differs from 4.1.3"


def test_a_cell_for_a_phase_without_stacking_model_changes_only_labels():
    """CeO2 indexed against its own cell: every peak is single and used, and every number stays as in 4.1.3."""
    prof = InstrumentProfile.load(os.path.join(EX, "SYNTHETIC_LaB6_profile.json"))
    name = rs.SAMPLES[0]
    s = AnalysisSettings(phases=[{"cell": [5.411] * 3 + [90] * 3, "space_group": "Fm-3m", "name": "CeO2"}])
    res = run_analysis(load_pattern(os.path.join(EX, name)), prof, s)
    assert all(p.status == "single" and p.use for p in res.peaks)
    got = _normal({k: v for k, v in session_dict(res).items() if k not in rs.VOLATILE + ("indexing",)})
    with open(DATA, encoding="utf-8") as f:
        want = json.load(f)[name]["session"]
    label_keys = {"hkl", "phase", "status", "two_theta_calc", "components", "index_note"}
    strip = lambda peaks: [{k: v for k, v in p.items() if k not in label_keys} for p in peaks]  # noqa: E731
    assert strip(got["peaks"]) == strip(want["peaks"])
    for m in (got["methods"], want["methods"]):           # per-reflection rows carry the hkl label too
        for r in m.values():
            r["per_peak"] = strip(r.get("per_peak") or [])
    assert got["methods"] == want["methods"]
    assert got["headline"] == want["headline"]
    assert [f for f in got["findings"] if f["topic"] != "Indexing"] == want["findings"]
