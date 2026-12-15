"""
Negative control on NIST SRM 660c (LaB6) laboratory scans: a sharp standard analysed as a sample.

The data are NIST's SRM 660c certification scans (NIST divergent-beam diffractometer, Cu Kα,
post-specimen graphite analyser), released as srm_660c_cifs_20201029_081700.zip with the SRM 1979
data (https://doi.org/10.18434/M32269). They are not in this repository. Unpack the zip and run

    python validation/srm660c_null.py /path/to/srm_660c_cifs_20201029_081700 [--profile 100a]

One scan calibrates the instrument; every other scan is then analysed as a sample with that
profile. Völva must not report a crystallite size for any of them: the expected result is a
lower bound only ("beyond the reliable range").
"""

from __future__ import annotations

import argparse
import csv
import glob
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

from volva.instrument import calibrate_from_standard  # noqa: E402
from volva.io import load_pattern  # noqa: E402
from volva.pipeline import AnalysisSettings, resolve_wavelength, run_analysis  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folder")
    ap.add_argument("--profile", default="100a", help="scan used for the instrument profile")
    ap.add_argument("--out", default=os.path.join(HERE, "results_srm1979"))
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    files = sorted(glob.glob(os.path.join(a.folder, "660_cert_cif_*.cif")))
    std = next(f for f in files if f.endswith(f"_{a.profile}.cif"))
    wl = resolve_wavelength(AnalysisSettings())
    prof, log, _, _ = calibrate_from_standard(load_pattern(std), wl)
    if prof is None:
        print("\n".join(log[-10:]))
        return 1
    print(prof.summary())
    rows = []
    for f in files:
        if f == std:
            continue
        res = run_analysis(load_pattern(f), prof, AnalysisSettings())
        it = res.interpretation
        n_lim = sum(p.resolution_limited for p in res.peaks)
        size_quoted = it.headline_size if it is not None else float("nan")
        rows.append(dict(file=os.path.basename(f), verdict=it.verdict if it else "", headline=it.headline if it else "",
                         resolution_limited=n_lim, peaks=len(res.peaks), size_quoted=size_quoted))
        print(f"{os.path.basename(f)}: {n_lim}/{len(res.peaks)} at the resolution limit; {it.verdict}")
    out = os.path.join(a.out, f"srm660c_null_profile_{a.profile}.csv")
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    ok = sum(1 for r in rows if "lower bound" in r["verdict"].lower() or "not reported" in r["verdict"].lower())
    print(f"{ok}/{len(rows)} scans gave no size (lower bound only)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
