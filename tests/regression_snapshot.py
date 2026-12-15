"""
The numbers that 4.1.3 reports for the shipped examples, for the regression test.

`python tests/regression_snapshot.py` writes tests/data/regression_4_1_3.json. It was
run on main at d7eb0b6 (4.1.3), before any 4.2 change; test_regression_413.py checks
that an analysis without a cell or CIF still gives exactly these numbers.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)

from volva.instrument import InstrumentProfile  # noqa: E402
from volva.io import load_pattern  # noqa: E402
from volva.pipeline import AnalysisSettings, run_analysis  # noqa: E402
from volva.report import session_dict  # noqa: E402

EX = os.path.join(ROOT, "examples")
SAMPLES = ["SYNTHETIC_CeO2_Lvol34nm.xy", "SYNTHETIC_CeO2_Lvol34nm_strain0.106pc.xy"]
# Fields that record when and with which version the run was made, not what it found.
VOLATILE = ("provenance", "log")


def snapshot():
    prof = InstrumentProfile.load(os.path.join(EX, "SYNTHETIC_LaB6_profile.json"))
    out = {}
    for name in SAMPLES:
        res = run_analysis(load_pattern(os.path.join(EX, name)), prof, AnalysisSettings())
        d = session_dict(res)
        out[name] = {k: v for k, v in d.items() if k not in VOLATILE}
    return out


if __name__ == "__main__":
    path = os.path.join(HERE, "data", "regression_4_1_3.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(snapshot(), f, indent=1, ensure_ascii=False, sort_keys=True)
    print("wrote", path)
