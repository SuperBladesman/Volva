"""
In-plane microstrain on the ABC validation grid (#71): does a strain on the one in-plane line lower B_rod?

    python validation/grid_inplane.py generate [--jobs 2] [--draws 3]
    python validation/grid_inplane.py analyse  [--jobs 2]
    python validation/grid_inplane.py summary

Explicit-stack P3-like patterns (R-3m, a = 2.89 Å, d = 5.6 Å, Cu Kα, 10–100° 2θ: 110 is the only hk0 line)
with twins at p = 0.05 and 0.10, median thickness N = 40 slabs and median diameter W = 20 nm, as in the
main grid (validation/grid.py), and with each crystal's in-plane lattice parameter spread by a relative SD
e_ab = 0, 0.001 or 0.002 (validation/explicit.py). Each strained pattern uses the seeds of its unstrained
twin, for the sample and for the noise, so the two differ by the strain alone; the e_ab = 0 patterns are
the main grid's own cases, remade here and checked against its .npz files where those exist. The instrument
is the main grid's (validation/generate.py). truth.json also records the spread the 400 drawn crystals
actually have, volume-weighted (e_ab_realised), which differs from e_ab by sampling.

A Williamson–Hall strain of e_WH = sqrt(pi / 2) e_ab broadens the in-plane direction only: 110 by
2 e_WH d*, 00l not at all, and the other lines by 2 e_WH d*(xy)^2 / d*.

Writes validation/grid_inplane/{sample,patterns}/ (not committed), truth.json, results.csv and summary.md.
"""

from __future__ import annotations

import argparse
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
OUT = os.path.join(HERE, "grid_inplane")

import grid  # noqa: E402  (the main grid: cell, names, generator and analysis)

E_AB = (0.0, 0.001, 0.002)
CASES = [("ABC", "twin", p, 40, 20.0, e) for p in (0.05, 0.10) for e in E_AB]


def name_of(kind, fault, p, N, W, e):
    base = grid.name_of(kind, fault, p, N, W)
    return base if e == 0 else f"{base}_eab{1000 * e:g}e-3"


def _make(case):
    import explicit
    kind, fault, p, N, W, e = case
    name = name_of(*case)
    path = os.path.join(OUT, "sample", name + ".npz")
    g = grid._gen()
    if not os.path.exists(path):
        seed = zlib.crc32(grid.name_of(kind, fault, p, N, W).encode())       # the unstrained twin's seed
        y, Lc, Lab = explicit.powder(kind, fault, p, N, W, a=grid.A, d=grid.D, tt=g.FINE, lam=g.LAM1, n_seq=400,
                                     n_pts=3_000_000, seed=seed, e_ab=e)
        np.savez_compressed(path, tt=g.FINE.astype(np.float32), y=y.astype(np.float32), L_c=Lc, L_ab=Lab)
    return name


def generate(jobs, draws):
    os.makedirs(os.path.join(OUT, "sample"), exist_ok=True)
    with Pool(jobs) as pool:
        for name in pool.imap_unordered(_make, CASES):
            print("made", name, flush=True)
    # the unstrained patterns must be the main grid's: the same seed and code give the same sample
    for case in CASES:
        if case[-1] == 0:
            mine = np.load(os.path.join(OUT, "sample", name_of(*case) + ".npz"))
            main = os.path.join(grid.OUT, "sample", name_of(*case) + ".npz")
            if os.path.exists(main):
                same = np.array_equal(mine["y"], np.load(main)["y"])
                print(f"{name_of(*case)}: {'identical to' if same else 'DIFFERS FROM'} the main grid's sample")
    rebuild(draws)


def _realised(case) -> float:
    """The in-plane spread the drawn crystals actually have, weighted by their volume (which their scattering
    follows): 400 crystals give it only to a few per cent of e_ab."""
    import explicit
    kind, fault, p, N, W, e = case
    seed = zlib.crc32(grid.name_of(kind, fault, p, N, W).encode())
    rng = np.random.default_rng(seed)
    Ns, Ws, _, _ = explicit.size_ensemble(N, W, 400, rng, 0.4, grid.D)      # the generator's first draws
    z = np.random.default_rng([seed, 7]).standard_normal(400)
    w = Ns * Ws ** 2
    a = 1.0 + e * z
    m = np.average(a, weights=w)
    return float(np.sqrt(np.average((a - m) ** 2, weights=w)) / m)


def rebuild(draws=3):
    from volva.instrument import InstrumentProfile
    g = grid._gen()
    prof = InstrumentProfile.load(os.path.join(ROOT, "examples", "SYNTHETIC_LaB6_profile.json"))
    pat = os.path.join(OUT, "patterns")
    os.makedirs(pat, exist_ok=True)
    truth = {}
    for case in CASES:
        name = name_of(*case)
        d = np.load(os.path.join(OUT, "sample", name + ".npz"))
        kind, fault, p, N, W, e = case
        # every pattern takes its unstrained twin's noise, which is the main grid's
        files = g.write_patterns(name, d["tt"].astype(float), d["y"].astype(float), prof, draws, pat,
                                 seed_name=grid.name_of(kind, fault, p, N, W))
        for k, fn in enumerate(files):
            truth[fn] = dict(kind=kind, fault=fault, p=p, N=N, W_nm=W, a=grid.A, c=3 * grid.D,
                             L_c_nm=float(d["L_c"]), L_ab_nm=float(d["L_ab"]), e_ab=e,
                             e_wh_inplane=float(np.sqrt(np.pi / 2) * e), e_ab_realised=_realised(case),
                             draw=k + 1, generator="explicit")
    with open(os.path.join(OUT, "truth.json"), "w", encoding="utf-8") as f:
        json.dump(truth, f, indent=1)


def _analyse(item):
    fn, t = item
    grid_out = grid.OUT
    grid.OUT = OUT                       # read this grid's patterns with the main grid's analysis
    try:
        row = grid._analyse((fn, t, False))
    finally:
        grid.OUT = grid_out
    return row


def analyse(jobs):
    import pandas as pd
    truth = json.load(open(os.path.join(OUT, "truth.json"), encoding="utf-8"))
    with Pool(jobs) as pool:
        rows = list(pool.imap_unordered(_analyse, list(truth.items())))
    for r in rows:
        print(r["file"], r["verdict"], flush=True)
    df = pd.DataFrame(rows).merge(pd.DataFrame.from_dict(truth, orient="index").rename_axis("file").reset_index(),
                                  on="file")
    df.sort_values(["p", "e_ab", "draw"]).to_csv(os.path.join(OUT, "results.csv"), index=False)


def summary():
    import pandas as pd
    df = pd.read_csv(os.path.join(OUT, "results.csv"))
    lines = ["# In-plane microstrain on the ABC grid (#71)", "",
             "Generated by `python validation/grid_inplane.py summary` from `validation/grid_inplane/results.csv`. "
             "Twins, N = 40 slabs, W = 20 nm; e_ab is the relative SD of the in-plane lattice parameter between "
             "crystallites as set, and as the 400 drawn crystals have it (volume-weighted); e_WH = 1.2533 times "
             "the realised spread is the Williamson–Hall strain in the plane (none along c). Each strained pattern "
             "shares its unstrained twin's sample and noise draws. Means over the noise draws, ± their SD; Δ is the "
             "change from the unstrained twin, draw by draw.", "",
             "| p | e_ab | realised | e_WH / % | n | L_ab / true | twin p recovered | Δp | B_rod / 10⁻³ nm⁻¹ | ΔB_rod | "
             "strain in fit | in-plane caution | verdicts |",
             "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for (p, e), g in df.groupby(["p", "e_ab"]):
        base = df[(df.p == p) & (df.e_ab == 0)].set_index("draw")
        gg = g.set_index("draw")
        dp = (gg.p_twin - base.p_twin).dropna()
        db = 1000 * (gg.B_rod - base.B_rod).dropna()
        vc = ", ".join(f"{k} {v}" for k, v in g.verdict.value_counts().items())
        er = float(g.e_ab_realised.iloc[0])
        lines.append(f"| {p:.2f} | {e:g} | {er:.5f} | {100 * np.sqrt(np.pi / 2) * er:.3f} | {len(g)} | "
                     f"{(g.L_ab / g.L_ab_nm).mean():.3f} ± {(g.L_ab / g.L_ab_nm).std(ddof=1):.3f} "
                     f"| {g.p_twin.mean():.4f} ± {g.p_twin.std(ddof=1):.4f} | {dp.mean():+.4f} | "
                     f"{1000 * g.B_rod.mean():.2f} ± {1000 * g.B_rod.std(ddof=1):.2f} | {db.mean():+.2f} | "
                     f"{int(g.strain_in_fit.sum())} of {len(g)} | "
                     f"{int(g.inplane_untested.fillna('').astype(str).str.len().gt(0).sum())} of {len(g)} | {vc} |")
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
