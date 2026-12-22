"""
Faults, an a–c cross strain, or both: does Völva tell them apart? (VALIDATION.md section 10)

Synthetic ABC-stacked patterns (tests/synth.py, L_c 20 nm, L_ab 40 nm, Poisson noise) with a known fault term B_rod and
a known cross strain s, 40 noise draws each, analysed with 200 Monte Carlo draws.

    python validation/cross_strain.py [--draws 40] [--volva FOLDER] [--label NAME]

--volva runs another copy of Völva (a checkout of an earlier release) on the same patterns.
Writes validation/results_peak_uncertainties/e_cross_strain_NAME.csv, one row per pattern.
"""

from __future__ import annotations

import argparse
import collections
import csv
import os
import sys
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
CASES = ((0.02, 0.0075), (0.02, 0.004), (0.0, 0.0075), (0.02, 0.0), (0.0, 0.0))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--draws", type=int, default=40)
    ap.add_argument("--volva", default=ROOT, help="folder that holds the volva package to test")
    ap.add_argument("--label", default="now")
    a = ap.parse_args(argv)
    sys.path[:0] = [a.volva, os.path.join(ROOT, "tests")]
    warnings.simplefilter("ignore")
    import synth
    from volva.constants import WAVELENGTHS
    from volva.instrument import calibrate_from_standard
    from volva.io import Pattern
    from volva.pipeline import AnalysisSettings, run_analysis
    t, y, _ = synth.pattern(synth.LAB6(), None, 0, seed=101)
    prof = calibrate_from_standard(Pattern(t, y, path="lab6.xy"), WAVELENGTHS["Cu Ka"])[0]
    cell = [2.89, 2.89, 16.8, 90, 90, 120]
    phase = {"cell": cell, "space_group": "R -3 m", "name": "P3"}
    rows = []
    for b, s in CASES:
        seen = collections.Counter()
        for k in range(100, 100 + a.draws):
            t, y, _ = synth.layered_pattern(cell, "R -3 m", Lc=20, Lab=40, B_rod=b, seed=k, cross=s)
            fr = run_analysis(Pattern(t, y, path="p3.xy"), prof,
                              AnalysisSettings(phases=[phase], stacking="auto", mc_samples=200)).stacking.faults
            seen[fr.verdict_key] += 1
            rows.append(dict(B_rod_true=b, cross_strain_true=s, seed=k, verdict=fr.verdict_key,
                             control=fr.control.get("status"), joint_used=bool(fr.joint.get("used")),
                             B_rod=round(float(fr.B_rod), 5), B_rod_err=round(float(fr.B_rod_err), 5)))
        F = [r["B_rod"] for r in rows if r["B_rod_true"] == b and r["cross_strain_true"] == s
             and r["verdict"] == "faulted"]
        print(f"B_rod {b}, s {s}: {dict(seen)}" + (f"; Faulted B_rod {min(F):.3f}–{max(F):.3f}, median {np.median(F):.3f}"
                                                    if F else ""), flush=True)
    out = os.path.join(HERE, "results_peak_uncertainties")
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, f"e_cross_strain_{a.label}.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
