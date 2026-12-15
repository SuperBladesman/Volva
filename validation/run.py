"""
Run Völva on the 4.2 validation patterns and summarise recovery against the true values.

    python validation/run.py [--patterns validation/patterns] [--out validation/results.csv]

Every pattern is analysed with the P3 cell it was made with (a = 2.89 Å, c = 16.8 Å, R-3m) and the
instrument profile it was convolved with, with Völva's default settings. Writes one row per
pattern and prints the recovery and verdict tables used in VALIDATION.md.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
warnings.filterwarnings("ignore")

from volva.instrument import InstrumentProfile  # noqa: E402
from volva.io import load_pattern  # noqa: E402
from volva.pipeline import AnalysisSettings, run_analysis  # noqa: E402


def analyse(path, prof, cell, sg="R -3 m", mc=300, breadth="total"):
    res = run_analysis(load_pattern(path), prof, AnalysisSettings(
        phases=[{"cell": cell, "space_group": sg, "name": "P3"}], mc_samples=mc, stacking="auto",
        stacking_breadth=breadth))
    st = res.stacking
    fr = st.faults if st is not None else None
    row = dict(file=os.path.basename(path), verdict=fr.verdict_key if fr is not None else "",
               verdict_text=res.interpretation.verdict,
               n_unindexed=sum(1 for p in res.peaks if p.status == "unindexed"))
    if st is not None and st.fit_ok:
        row.update(L_c=st.L_c, L_c_err=st.L_c_err, L_ab=st.L_ab, L_ab_err=st.L_ab_err)
    if fr is not None and fr.assessed:
        row.update(B_rod=fr.B_rod, B_rod_err=fr.B_rod_err, resolved=fr.resolved, Lambda_c=fr.Lambda_c,
                   projection_p=fr.projection.get("p"), unaffected_p=fr.unaffected.get("p"),
                   control=fr.control.get("status"), shift=fr.shift.get("status", ""))
        for p in fr.probabilities:
            row[f"p_{p.model}"], row[f"p_{p.model}_err"] = p.value, p.err
            row[f"p_{p.model}_method"] = p.method
    return row


def summarise(rows, truth):
    import pandas as pd
    df = pd.DataFrame(rows)
    t = pd.DataFrame.from_dict(truth, orient="index")
    t.index.name = "file"
    df = df.merge(t.reset_index(), on="file")
    out = []
    for (fault, p), g in df.groupby(["fault", "p"]):
        col = {"twin": "p_twin", "inversion": "p_inversion"}.get(fault)
        rec = g[col] if col in g else g.get("p_twin")
        err = g[col + "_err"] if col and col + "_err" in g else None
        cover = (np.abs(rec - p) <= 2 * err).mean() if err is not None else np.nan
        out.append(dict(fault=fault, p=p, n=len(g),
                        p_rec=f"{rec.mean():.4f} ± {rec.std(ddof=1):.4f}" if len(g) > 1 else f"{rec.mean():.4f}",
                        bias=f"{(rec.mean() - p) / p * 100:+.0f} %" if p > 0 else "",
                        coverage_2sigma=f"{100 * cover:.0f} %" if np.isfinite(cover) else "",
                        L_c=f"{g.L_c.mean():.1f} (true {g.L_c_nm.iloc[0]:.1f})",
                        L_ab=f"{g.L_ab.mean():.1f} (true {g.L_ab_nm.iloc[0]:.1f})" if "L_ab_nm" in g else f"{g.L_ab.mean():.1f} (W {g.W_nm.iloc[0]:g})",
                        verdicts="; ".join(f"{k} {v}" for k, v in g.verdict.value_counts().items())))
    return df, pd.DataFrame(out)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--patterns", default=os.path.join(HERE, "patterns"))
    ap.add_argument("--out", default=os.path.join(HERE, "results.csv"))
    ap.add_argument("--mc", type=int, default=300)
    ap.add_argument("--breadth", default="total", choices=["lorentzian", "total", "auto"])
    a = ap.parse_args(argv)
    prof = InstrumentProfile.load(os.path.join(os.path.dirname(HERE), "examples", "SYNTHETIC_LaB6_profile.json"))
    truth = json.load(open(os.path.join(HERE, "truth.json"), encoding="utf-8"))
    if not all(os.path.exists(os.path.join(a.patterns, fn)) for fn in truth):
        # *.xy files are not committed (the repository ignores them); remake them from the DIFFaX output
        import importlib.util
        spec = importlib.util.spec_from_file_location("volva_validation_generate", os.path.join(HERE, "generate.py"))
        gen = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(gen)
        gen.rebuild(a.patterns)
    rows = []
    for fn in sorted(truth):
        t = truth[fn]
        rows.append(analyse(os.path.join(a.patterns, fn), prof, [t["a"], t["a"], t["c"], 90, 90, 120], mc=a.mc,
                            breadth=a.breadth))
        print(fn, rows[-1]["verdict"], flush=True)
    df, summ = summarise(rows, truth)
    df.to_csv(a.out, index=False)
    print(summ.to_string(index=False))
    return df, summ


if __name__ == "__main__":
    main()
