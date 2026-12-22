"""
Do the uncertainties of Völva's peak fits match the real scatter, and what do they change? (VALIDATION.md section 10)

Three ways to fit and quote a peak are compared on the same patterns:

* old:      every point has the same weight, and the covariance takes the noise to be the same at every point
            (Völva to 4.3.1);
* new:      the same fit, with the covariance for the noise the points really have (Völva now);
* weighted: every point weighted by 1/noise. Not used by Völva; tested as the obvious alternative.

    python validation/peak_uncertainties.py [--draws 60] [--decisions 24] [--srm660c FOLDER] [--srm1979 FOLDER]

A. Synthetic CeO2 (Cu Kα doublet, Poisson noise): the SD of the fitted FWHM over the draws, over its median quoted
   uncertainty, for each reflection. 1 is right; above 1 the uncertainty is too small.
B. The same patterns through the whole analysis, old against new: how often each decision is taken.
C. NIST SRM 660c: the same LaB6 in 20 scans. The scatter includes differences between the scans.
D. NIST SRM 1979: validation/srm1979.py run for each of the three.
"""

from __future__ import annotations

import argparse
import contextlib
import csv
import glob
import os
import sys
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE), os.path.join(os.path.dirname(HERE), "tests"), HERE]

import synth  # noqa: E402

import volva.peaks as P  # noqa: E402
from volva.background import auto_half_width, local_noise, snip  # noqa: E402
from volva.constants import WAVELENGTHS  # noqa: E402
from volva.instrument import calibrate_from_standard  # noqa: E402
from volva.io import Pattern, load_pattern  # noqa: E402
from volva.pipeline import AnalysisSettings, run_analysis  # noqa: E402

CU = WAVELENGTHS["Cu Ka"]
WAYS = ("old", "new", "weighted")


@contextlib.contextmanager
def way(name):
    """Run the block with one of the three ways to fit."""
    once, solve = P._fit_once, P._solve
    P.UNIFORM_NOISE = name != "new"          # with weighted residuals the uniform-noise formula is the right one
    if name == "weighted":
        def fit_once(x, y, sw, *a, **k):
            s = np.maximum(sw, 1e-12)

            def weighted(model, x, y, v0, lo, hi, free):
                class Scaled:
                    def __call__(self, x, v):
                        return model(x, v) / s
                return solve(Scaled(), x, y / s, v0, lo, hi, free)
            P._solve = weighted
            try:
                return once(x, y, sw, *a, **k)
            finally:
                P._solve = solve
        P._fit_once = fit_once
    try:
        yield
    finally:
        P._fit_once, P._solve, P.UNIFORM_NOISE = once, solve, False


def _write(out, name, rows):
    with open(os.path.join(out, name), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def coverage(draws, out):
    tt = np.arange(20, 125, 0.02)
    rows = []
    for D, scale in ((10, 2e4), (20, 2e4), (20, 2e3), (60, 2e4), (60, 2e3)):
        acc = {w: {} for w in WAYS}
        for s in range(draws):
            t, y, truth = synth.pattern(synth.CEO2(), D, 0, tt=tt, seed=5000 + s, scale=scale)
            bg = snip(t, y, auto_half_width(t, y)[0])
            noise = local_noise(y, bg)
            cands = P.detect_peaks(t, y - bg, CU, noise=noise)
            for w in WAYS:
                with way(w):
                    for f in P.fit_all(t, y - bg, cands, CU, noise=noise):
                        if f.accepted:
                            k = int(np.argmin([abs(q["tt"] - f.center) for q in truth]))
                            acc[w].setdefault(k, []).append((f.fwhm, f.fwhm_err, truth[k]["fwhm_tot"]))
        for w in WAYS:
            o = np.array([(a[:, 0].std(ddof=1) / np.median(a[:, 1]), a[:, 0].std(ddof=1) / a[0, 2],
                           a[:, 0].mean() / a[0, 2] - 1)
                          for a in map(np.array, acc[w].values()) if len(a) >= 0.8 * draws])
            rows.append(dict(D_nm=D, scale=scale, way=w, reflections=len(o),
                             scatter_over_quoted_median=round(np.median(o[:, 0]), 3),
                             scatter_over_quoted_min=round(o[:, 0].min(), 3),
                             scatter_over_quoted_max=round(o[:, 0].max(), 3),
                             scatter_pct=round(100 * np.median(o[:, 1]), 3),
                             bias_pct=round(100 * np.median(o[:, 2]), 3)))
            print(rows[-1], flush=True)
    _write(out, "a_coverage.csv", rows)


def decisions(draws, out):
    refl, tt = synth.CEO2(), np.arange(10, 125, 0.02)
    lv = 1.0 / (0.94 * np.pi / 2)                       # the generator's size to <L>vol
    odd = round(refl[3][0], 3)
    big = {round(p, 3) for i, (p, _) in enumerate(refl) if i % 2 == 0}
    cases = {"5 nm": dict(D=5), "10 nm": dict(D=10), "20 nm, weak": dict(D=20, scale=2e3), "50 nm": dict(D=50),
             "50 nm, weak": dict(D=50, scale=2e3), "150 nm": dict(D=150),
             "50 nm, strain 0.1 %": dict(D=50, eps=0.001), "50 nm, strain 0.03 %": dict(D=50, eps=0.0003),
             "one odd line": dict(D=lambda q: 8 if round(q, 3) == odd else 50),
             "lines of 80 and 30 nm": dict(D=lambda q: 80 if round(q, 3) in big else 30)}
    rows = []
    for w in ("old", "new"):
        with way(w):
            t, y, _ = synth.pattern(synth.LAB6(), None, 0, tt=tt, seed=101)
            prof = calibrate_from_standard(Pattern(t, y, path="lab6.xy"), CU)[0]
            for name, c in cases.items():
                size, aniso, strain, z = [], 0, 0, []
                plain = not callable(c["D"]) and not c.get("eps")
                for s in range(draws):
                    kw = {"scale": c["scale"]} if "scale" in c else {}
                    t, y, _ = synth.pattern(refl, c["D"], c.get("eps", 0), tt=tt, seed=9000 + s, **kw)
                    r = run_analysis(Pattern(t, y, path="s.xy"), prof, AnalysisSettings())
                    it = r.interpretation
                    size.append(it.headline_size)
                    aniso += bool(it.anisotropic)
                    strain += it.strain_state == "resolved"
                    if plain:
                        for p in r.peaks:
                            if p.beta_s > 0 and not p.resolution_limited:
                                L = CU["ka1"] / (p.beta_s * np.cos(p.theta))
                                z.append((L - c["D"] * lv) / (L * p.beta_s_err / p.beta_s))
                z = np.abs(z)
                known = not callable(c["D"])
                rows.append(dict(way=w, case=name, draws=draws,
                                 headline_over_truth=round(np.nanmean(size) / (c["D"] * lv), 4) if known else "",
                                 headline_sd_pct=round(100 * np.nanstd(size) / np.nanmean(size), 2),
                                 anisotropic=aniso, strain_resolved=strain,
                                 lines_within_2su_pct=round(100 * np.mean(z < 2), 1) if len(z) else ""))
                print(rows[-1], flush=True)
    _write(out, "b_decisions.csv", rows)


def srm660c(folder, out):
    files = sorted(glob.glob(os.path.join(folder, "660_cert_cif_*.cif")))
    rows = []
    for w in WAYS:
        lines, rms = {}, []
        with way(w):
            for f in files:
                prof, _, fits, _ = calibrate_from_standard(load_pattern(f), CU)
                rms.append(prof.rms_F)
                for p in fits:
                    if p.accepted:
                        lines.setdefault(round(p.center), []).append((p.fwhm, p.fwhm_err, p.eta))
        o = np.array([(a[:, 0].std(ddof=1) / np.median(a[:, 1]), a[:, 0].std(ddof=1) / a[:, 0].mean(),
                       a[:, 2].std(ddof=1)) for a in map(np.array, lines.values()) if len(a) >= 0.8 * len(files)])
        rows.append(dict(way=w, scans=len(files), reflections=len(o),
                         scatter_over_quoted_median=round(np.median(o[:, 0]), 3),
                         scatter_over_quoted_min=round(o[:, 0].min(), 3),
                         scatter_over_quoted_max=round(o[:, 0].max(), 3),
                         fwhm_scatter_pct=round(100 * np.median(o[:, 1]), 3), eta_scatter=round(np.median(o[:, 2]), 4),
                         rms_about_curve_deg=round(float(np.median(rms)), 5)))
        print(rows[-1], flush=True)
    _write(out, "c_srm660c.csv", rows)


def srm1979(folder, out):
    import srm1979 as srm
    rows = []
    for w in WAYS:
        sub = os.path.join(out, "scratch", w)
        with way(w):
            srm.main([folder, "--out", sub, "--mc", "300"])
        for nm in ("15", "60"):
            with open(os.path.join(sub, f"srm1979_{nm}nm_inst1_vs_certified.csv"), encoding="utf-8") as f:
                d = list(csv.DictReader(f))
            for q in ("vol", "area"):
                v = np.array([float(r[f"ratio_{q}"]) for r in d])
                rows.append(dict(way=w, powder=f"{nm} nm", mean=f"L_{q}", lines=len(d),
                                 within_certified_U=sum(r[f"within_U_{q}"] == "True" for r in d),
                                 median_ratio=round(float(np.nanmedian(v)), 3),
                                 rms_deviation=round(float(np.sqrt(np.nanmean((v - 1) ** 2))), 3)))
    for r in rows:
        print(r)
    _write(out, "d_srm1979.csv", rows)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--draws", type=int, default=60, help="noise draws per case in part A")
    ap.add_argument("--decisions", type=int, default=24, help="noise draws per case in part B")
    ap.add_argument("--srm660c", default=None, help="folder of the unpacked srm_660c_cifs zip (NIST mds2-2269)")
    ap.add_argument("--srm1979", default=None, help="folder of the unpacked srm_1979_cifs zip (NIST mds2-2269)")
    ap.add_argument("--out", default=os.path.join(HERE, "results_peak_uncertainties"))
    a = ap.parse_args(argv)
    warnings.simplefilter("ignore")
    os.makedirs(a.out, exist_ok=True)
    if a.draws:
        coverage(a.draws, a.out)
    if a.decisions:
        decisions(a.decisions, a.out)
    if a.srm660c:
        srm660c(a.srm660c, a.out)
    if a.srm1979:
        srm1979(a.srm1979, a.out)


if __name__ == "__main__":
    main()
