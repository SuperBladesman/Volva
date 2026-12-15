"""
What 4.1.3 reports for the shipped examples, for the regression test.

`python tests/regression_snapshot.py` writes tests/data/regression_4_1_3.json: the
session record (less provenance and log), the peaks and summary CSVs (less their
header lines), the methods text and the text report (less the run time, the log and
the version and DOI, which change with every release). It was run on main at d7eb0b6
(4.1.3), before any 4.2 change; test_regression_413.py checks that an analysis
without a cell or CIF still gives exactly this.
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
from volva.report import methods_text, session_dict, text_report, write_peaks_csv, write_summary_csv  # noqa: E402
import re  # noqa: E402
import tempfile  # noqa: E402

EX = os.path.join(ROOT, "examples")
SAMPLES = ["SYNTHETIC_CeO2_Lvol34nm.xy", "SYNTHETIC_CeO2_Lvol34nm_strain0.106pc.xy"]
# Fields that record when and with which version the run was made, not what it found.
VOLATILE = ("provenance", "log")


_VERSION = re.compile(r"Völva \d+\.\d+\.\d+(?: \([^)]*\))?")


def _csv_body(writer, res):
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, "x.csv")
        writer(res, p)
        with open(p, encoding="utf-8") as f:
            return [line.rstrip("\n") for line in f if not line.startswith("#")]


def _report(res):
    """The text report without its run line, its log and any version string."""
    lines = text_report(res).splitlines()
    lines = lines[:lines.index("LOG")] if "LOG" in lines else lines
    return [_VERSION.sub("Völva VERSION", line) for line in lines if not line.startswith("Run: ")]


def record(res):
    d = session_dict(res)
    return {
        "session": {k: v for k, v in d.items() if k not in VOLATILE},
        "peaks_csv": _csv_body(write_peaks_csv, res),
        "summary_csv": _csv_body(write_summary_csv, res),
        "methods_text": _VERSION.sub("Völva VERSION", methods_text(res, with_citation=False)),
        "report": _report(res),
    }


def snapshot():
    prof = InstrumentProfile.load(os.path.join(EX, "SYNTHETIC_LaB6_profile.json"))
    out = {}
    for name in SAMPLES:
        out[name] = record(run_analysis(load_pattern(os.path.join(EX, name)), prof, AnalysisSettings()))
    return out


if __name__ == "__main__":
    path = os.path.join(HERE, "data", "regression_4_1_3.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(snapshot(), f, indent=1, ensure_ascii=False, sort_keys=True)
    print("wrote", path)
