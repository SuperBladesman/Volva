"""
The 4.2 validation grid (#65): explicit-stack patterns over fault model, probability and crystallite
size, analysed by Völva, with bias, spread, 2-sigma coverage and verdict rates.

    python validation/grid.py generate [--jobs 2] [--draws 3]
    python validation/grid.py analyse  [--jobs 2]
    python validation/grid.py summary

The committed results.csv was analysed with the code of commit 260586b, before the ABC detection
limit (FAULT_DETECTION_DB_ABC) was set from it; the summary applies that limit to the same fits, which
changes verdicts only.

Generation writes the noise-free patterns to validation/grid/sample/*.npz (not committed, 11 MB;
`generate` remakes them exactly, as every case has a fixed seed, in about 25 minutes on two cores) and
the truth to validation/grid/truth.json; the noisy .xy patterns (validation/grid/patterns, not committed) are
remade from the .npz by the same instrument, Kα2 and noise steps as validation/generate.py. Analysis
writes validation/grid/results.csv and summary writes validation/grid/summary.md.

Grid:
- ABC stacking (P3-like, R-3m): twins and isolated inversions, p = 0, 0.02, 0.05, 0.10, 0.20;
  median thickness N = 20, 40, 100 slabs; median diameter W = 10, 20, 50 nm.
- Two-layer stacking (P2-like, P6_3/mmc): persistent and isolated faults, p = 0, 0.02, 0.05, 0.10;
  N = 40, W = 20 nm.
- Negative control: the two-layer patterns analysed with an ABC (R-3m) cell, the wrong model.
Not covered here: a-c cross strain and an O3 intergrowth, which the explicit generator does not model.
In-plane microstrain is covered by validation/grid_inplane.py (#71).
"""

from __future__ import annotations

import argparse
import importlib.util
import itertools
import json
import os
import sys
import warnings
import zlib
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
OUT = os.path.join(HERE, "grid")


def _gen():
    spec = importlib.util.spec_from_file_location("volva_validation_generate", os.path.join(HERE, "generate.py"))
    g = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(g)
    return g


A, D = 2.89, 5.6
ABC_CASES = [("ABC", f, p, N, W) for f in ("twin", "inversion") for p in (0.02, 0.05, 0.10, 0.20)
             for N in (20, 40, 100) for W in (10.0, 20.0, 50.0)] + \
            [("ABC", "twin", 0.0, N, W) for N in (20, 40, 100) for W in (10.0, 20.0, 50.0)]
TWO_CASES = [("two-layer", f, p, 40, 20.0) for f in ("persistent", "isolated") for p in (0.02, 0.05, 0.10)] + \
            [("two-layer", "persistent", 0.0, 40, 20.0)]
CASES = ABC_CASES + TWO_CASES


def name_of(kind, fault, p, N, W):
    stem = "P3" if kind == "ABC" else "P2"
    return f"{stem}_{fault if p > 0 else 'none'}_p{p:.2f}_N{N}_W{W:g}nm"


def _make(case):
    import explicit
    kind, fault, p, N, W = case
    name = name_of(*case)
    path = os.path.join(OUT, "sample", name + ".npz")
    g = _gen()
    if not os.path.exists(path):
        y, Lc, Lab = explicit.powder(kind, fault, p, N, W, a=A, d=D, tt=g.FINE, lam=g.LAM1, n_seq=400,
                                     n_pts=3_000_000, seed=zlib.crc32(name.encode()))
        np.savez_compressed(path, tt=g.FINE.astype(np.float32), y=y.astype(np.float32), L_c=Lc, L_ab=Lab)
    return name


def generate(jobs, draws):
    os.makedirs(os.path.join(OUT, "sample"), exist_ok=True)
    # longest first, so the pool ends together
    cases = sorted(CASES, key=lambda c: -c[3])
    with Pool(jobs) as pool:
        for name in pool.imap_unordered(_make, cases):
            print("made", name, flush=True)
    rebuild(draws)


def rebuild(draws=3):
    from volva.instrument import InstrumentProfile
    g = _gen()
    prof = InstrumentProfile.load(os.path.join(ROOT, "examples", "SYNTHETIC_LaB6_profile.json"))
    pat = os.path.join(OUT, "patterns")
    os.makedirs(pat, exist_ok=True)
    truth = {}
    for case in CASES:
        name = name_of(*case)
        d = np.load(os.path.join(OUT, "sample", name + ".npz"))
        files = g.write_patterns(name, d["tt"].astype(float), d["y"].astype(float), prof, draws, pat)
        kind, fault, p, N, W = case
        for k, fn in enumerate(files):
            truth[fn] = dict(kind=kind, fault=fault if p > 0 else "none", p=p, N=N, W_nm=W, a=A,
                             c=(3 if kind == "ABC" else 2) * D, L_c_nm=float(d["L_c"]), L_ab_nm=float(d["L_ab"]),
                             draw=k + 1, generator="explicit")
    with open(os.path.join(OUT, "truth.json"), "w", encoding="utf-8") as f:
        json.dump(truth, f, indent=1)


def _analyse(item):
    fn, t, control = item
    warnings.simplefilter("ignore")
    from volva.instrument import InstrumentProfile
    from volva.io import load_pattern
    from volva.pipeline import AnalysisSettings, run_analysis
    prof = InstrumentProfile.load(os.path.join(ROOT, "examples", "SYNTHETIC_LaB6_profile.json"))
    kind = t["kind"]
    if control:      # the wrong model: a two-layer pattern indexed with an ABC cell
        cell, sg, kind = [A, A, 3 * D, 90, 90, 120], "R -3 m", "ABC (wrong)"
    else:
        cell = [A, A, t["c"], 90, 90, 120]
        sg = "R -3 m" if t["kind"] == "ABC" else "P 63/m m c"
    res = run_analysis(load_pattern(os.path.join(OUT, "patterns", fn)), prof,
                       AnalysisSettings(phases=[{"cell": cell, "space_group": sg, "name": "L"}], mc_samples=300,
                                        stacking="auto"))
    st = res.stacking
    fr = st.faults if st is not None else None
    row = dict(file=fn, analysed_as=kind, verdict=fr.verdict_key if fr is not None else "no stacking result",
               n_lines=len(res.peaks), n_unindexed=sum(1 for p in res.peaks if p.status == "unindexed"))
    if st is not None and st.fit_ok:
        row.update(L_c=st.L_c, L_c_err=st.L_c_err, L_ab=st.L_ab, L_ab_err=st.L_ab_err, shape=st.shape,
                   strain_in_fit=st.strain_in_fit)
    if fr is not None and fr.assessed:
        row.update(B_rod=fr.B_rod, B_rod_err=fr.B_rod_err, control=fr.control.get("status"),
                   joint_used=bool(fr.joint.get("used")), projection_p=fr.projection.get("p"),
                   unaffected_p=fr.unaffected.get("p"), handover="; ".join(fr.handover),
                   inplane_untested=" ".join(getattr(fr, "inplane_untested", [])))
        for p in fr.probabilities:
            row[f"p_{p.model}"], row[f"p_{p.model}_err"] = p.value, p.err
    return row


def analyse(jobs):
    import pandas as pd
    truth = json.load(open(os.path.join(OUT, "truth.json"), encoding="utf-8"))
    items = [(fn, t, False) for fn, t in truth.items()]
    items += [(fn, t, True) for fn, t in truth.items() if t["kind"] == "two-layer"]
    rows = []
    with Pool(jobs) as pool:
        for row in pool.imap_unordered(_analyse, items):
            rows.append(row)
            print(row["file"], row["analysed_as"], row["verdict"], flush=True)
    df = pd.DataFrame(rows).merge(pd.DataFrame.from_dict(truth, orient="index").rename_axis("file").reset_index(),
                                  on="file")
    df.sort_values(["analysed_as", "kind", "fault", "p", "N", "W_nm", "draw"]).to_csv(
        os.path.join(OUT, "results.csv"), index=False)


MODEL_COL = {"twin": "p_twin", "inversion": "p_inversion", "persistent": "p_persistent", "isolated": "p_isolated"}


def summary():
    import pandas as pd
    df = pd.read_csv(os.path.join(OUT, "results.csv"))
    right = df[~df.analysed_as.str.contains("wrong")]
    lines = ["# Validation grid (#65): results", "",
             "Generated by `python validation/grid.py summary` from `validation/grid/results.csv`. "
             "Probabilities are those of the true fault model; bias is the mean over draws minus the truth; "
             "coverage is the share of draws whose value lies within 2σ of the truth.", ""]
    lines += ["## Fault probability by model and p (all sizes)", "",
              "| Stacking | Model | p | n | mean recovered | SD | bias | 2σ coverage | Faulted | Not separated | Not explained | No faulting | Other |",
              "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for (kind, fault, p), g in right.groupby(["kind", "fault", "p"]):
        col = MODEL_COL.get(fault, "p_twin" if kind == "ABC" else "p_persistent")
        v, e = g.get(col), g.get(col + "_err")
        vc = g.verdict.value_counts()
        known = ("faulted", "not separated", "not explained", "no faulting")
        other = int(sum(c for k, c in vc.items() if k not in known))
        cov = float(((v - p).abs() <= 2 * e).mean()) if v is not None and e is not None and p > 0 else np.nan
        lines.append(f"| {kind} | {fault} | {p:.2f} | {len(g)} | {v.mean():.4f} | {v.std(ddof=1):.4f} | "
                     f"{v.mean() - p:+.4f} | {'' if np.isnan(cov) else f'{100 * cov:.0f} %'} | "
                     + " | ".join(str(int(vc.get(k, 0))) for k in known) + f" | {other} |")
    lines += ["", "## Sizes (ABC, by N and W, all p)", "",
              "| N | W / nm | n | L_c / true | L_ab / true | cylinder chosen |", "|---|---|---|---|---|---|"]
    abc = right[right.kind == "ABC"]
    for (N, W), g in abc.groupby(["N", "W_nm"]):
        lines.append(f"| {N} | {W:g} | {len(g)} | {(g.L_c / g.L_c_nm).median():.3f} | "
                     f"{(g.L_ab / g.L_ab_nm).median():.3f} | {100 * (g['shape'] == 'cylinder').mean():.0f} % |")
    lines += ["", "## Probability recovered by size (ABC, p = 0.05 and 0.10)", "",
              "| N | W / nm | twin 0.05 | twin 0.10 | inversion 0.05 | inversion 0.10 |", "|---|---|---|---|---|---|"]
    for (N, W), g in abc.groupby(["N", "W_nm"]):
        cells = []
        for fault, p in (("twin", 0.05), ("twin", 0.10), ("inversion", 0.05), ("inversion", 0.10)):
            h = g[(g.fault == fault) & (np.isclose(g.p, p))]
            cells.append(f"{h[MODEL_COL[fault]].mean():.3f}" if len(h) else "")
        lines.append(f"| {N} | {W:g} | " + " | ".join(cells) + " |")
    unf = right[right.p == 0]
    lines += ["", "## False *Faulted* on unfaulted patterns", "",
              f"{int((unf.verdict == 'faulted').sum())} of {len(unf)} unfaulted patterns were called *Faulted*, and "
              f"{int((unf.verdict == 'not separated').sum())} *Faulting likely, not separated* "
              f"({', '.join(f'{k} {v}' for k, v in unf.verdict.value_counts().items())})."]
    # The ABC detection limit set from these results (FAULT_DETECTION_DB_ABC). It changes only verdicts:
    # a resolved fault term with d B_rod below the limit, and control lines that did not agree, is 'no faulting'.
    from volva import constants as C
    abc = right[right.kind == "ABC"].copy()
    abc["dB"] = abc.B_rod * abc.c / 30.0            # d = c / 3, c in Å, d in nm
    unf_abc = abc[abc.p == 0]
    q95 = float(unf_abc.dB.quantile(0.95))
    floor = C.FAULT_DETECTION_DB_ABC
    hit = abc.verdict.isin(["faulted", "not separated"]) & (abc.dB < floor) & (abc.control != "agree")
    abc["verdict_floor"] = np.where(hit, "no faulting", abc.verdict)
    lines += ["", "## ABC detection limit", "",
              f"On the {len(unf_abc)} unfaulted ABC patterns, d B_rod has mean {unf_abc.dB.mean():.4f}, SD "
              f"{unf_abc.dB.std(ddof=1):.4f} and 95th percentile {q95:.4f}. `FAULT_DETECTION_DB_ABC` = {floor:g}: a "
              "resolved fault term below it, when the control lines did not agree with the fault-free model, is "
              "reported as no faulting. Verdicts with the limit applied to the same fits:", "",
              "| p | " + " | ".join(sorted(abc.verdict_floor.unique())) + " |",
              "|---|" + "---|" * abc.verdict_floor.nunique()]
    cols = sorted(abc.verdict_floor.unique())
    for p, g in abc.groupby("p"):
        vc = g.verdict_floor.value_counts()
        lines.append(f"| {p:.2f} | " + " | ".join(str(int(vc.get(c, 0))) for c in cols) + " |")
    wrong = df[df.analysed_as.str.contains("wrong")]
    if len(wrong):
        lines += ["", "## Negative control: two-layer patterns analysed as ABC", "",
                  f"{len(wrong)} patterns: " + ", ".join(f"{k} {v}" for k, v in wrong.verdict.value_counts().items())
                  + f"; median unindexed peaks {wrong.n_unindexed.median():.0f} of {wrong.n_lines.median():.0f}."]
    open(os.path.join(OUT, "summary.md"), "w", encoding="utf-8").write("\n".join(lines) + "\n")
    print("\n".join(lines))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["generate", "rebuild", "analyse", "summary"])
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--draws", type=int, default=3)
    a = ap.parse_args(argv)
    if a.step == "generate":
        generate(a.jobs, a.draws)
    elif a.step == "rebuild":
        rebuild(a.draws)
    elif a.step == "analyse":
        analyse(a.jobs)
    else:
        summary()


if __name__ == "__main__":
    main()
