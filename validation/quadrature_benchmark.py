"""
Quadrature against component-wise removal of the instrument broadening.

A common way to remove the instrument's contribution is to subtract the
standard's total peak width from the observed one in quadrature,

    FWHM_s = sqrt(FWHM_obs^2 - FWHM_inst^2).

That is exact only when both profiles are Gaussian. Völva removes the
instrument component by component instead: Gaussian widths in quadrature and
Lorentzian widths linearly. That is exact for Voigt profiles, because the
convolution of two Voigt functions is a Voigt function whose Gaussian widths
add in quadrature and whose Lorentzian widths add linearly.

This script measures what the difference does to a crystallite size, in three
parts:

A. Exact algebra. For each instrument profile and size, the observed width is
   computed exactly (no fitting, no noise) and both corrections are applied.
   Component-wise removal recovers the sample width exactly by construction;
   the quadrature result is the bias of the shortcut itself.
B. Through the fit. Synthetic CeO2 patterns (Cu Kα doublet, Poisson noise)
   are made with the same instrument profile and analysed by Völva. For every
   fitted line, the sample width from Völva's component-wise correction and the
   sample width from quadrature subtraction of the fitted total widths are
   compared with the true one. The synthetic patterns use Völva's own Voigt
   model, so this part shows the fitting does not change the conclusion of A;
   it does not test the model itself.
C. Measured data. NIST's SRM 1979 certification patterns (APS 11-BM), with the
   nominal 11-BM profile, which is purely Gaussian and narrow. Both corrections
   are applied to the same fits.

Sizes are compared as ratios of widths: a size from either correction, divided
by the true size, equals the true sample width divided by the corrected one,
whatever constant (Scherrer K) is then used to convert a width to a size.

Instrument profiles:

* "NIST 660c lab": Völva's calibration of NIST's SRM 660c LaB6 scan 100a
  (NIST divergent-beam diffractometer, Cu Kα, post-specimen graphite
  analyser; data release mds2-2269, https://doi.org/10.18434/M32269).
* "Shipped synthetic": examples/SYNTHETIC_LaB6_profile.json, the profile that
  comes with Völva's examples.

The NIST data are not in this repository. Unpack the two zips from mds2-2269
and run

    python validation/quadrature_benchmark.py --srm660c FOLDER --srm1979 FOLDER

Without --srm660c only the shipped profile is used; without --srm1979 part C is
skipped. Outputs go to validation/results_quadrature/.
"""

from __future__ import annotations

import argparse
import csv
import glob
import json
import os
import sys
from itertools import permutations, product

import numpy as np
from scipy.special import voigt_profile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

from volva.instrument import InstrumentProfile, calibrate_from_standard  # noqa: E402
from volva.io import Pattern, load_pattern  # noqa: E402
from volva.pipeline import AnalysisSettings, resolve_wavelength, run_analysis  # noqa: E402
from volva.profiles import voigt_fwhm  # noqa: E402

LAM1, LAM2, R21 = 0.1540562, 0.1544390, 0.5   # Cu Kα1, Kα2 (nm) and their intensity ratio
A_CEO2 = 0.54113                              # nm
SIZES_A = [5.0, 10.0, 20.0, 50.0, 100.0, 200.0]
SIZES_B = [10.0, 20.0, 50.0, 100.0]
TT_RANGE = (25.0, 120.0)


# ---------------------------------------------------------------------------
def ceo2_reflections(tt_max=TT_RANGE[1]):
    """(2θ in degrees, multiplicity) for fluorite CeO2 (h, k, l all odd or all even) under Cu Kα1."""
    out = {}
    for h, k, l in product(range(9), repeat=3):
        if (h, k, l) == (0, 0, 0) or not (h >= k >= l) or not (h % 2 == k % 2 == l % 2):
            continue
        s = LAM1 * np.sqrt(h * h + k * k + l * l) / (2 * A_CEO2)
        if s >= 1:
            continue
        tt = 2 * np.degrees(np.arcsin(s))
        if not TT_RANGE[0] <= tt <= tt_max:
            continue
        mult = len(set(permutations((h, k, l)))) * 2 ** sum(1 for v in (h, k, l) if v)
        key = round(tt, 4)
        out[key] = (f"{h}{k}{l}", out.get(key, ("", 0))[1] + mult)
    return sorted((tt, hkl, m) for tt, (hkl, m) in out.items())


def size_fwhm_deg(L_vol_nm, tt):
    """Lorentzian FWHM (degrees 2θ) of size broadening with volume-weighted column length L_vol.

    For a Lorentzian the integral breadth is (π/2) × FWHM, and L_vol = λ / (β cos θ)."""
    th = np.radians(np.asarray(tt, float) / 2)
    beta = LAM1 / (L_vol_nm * np.cos(th))
    return np.degrees(beta * 2 / np.pi)


def quadrature(F_obs, F_inst):
    d = np.asarray(F_obs, float) ** 2 - np.asarray(F_inst, float) ** 2
    return np.sqrt(np.where(d > 0, d, np.nan))


# ---------------------------------------------------------------------------
def instruments(srm660c_folder):
    out = {}
    if srm660c_folder:
        files = sorted(glob.glob(os.path.join(srm660c_folder, "660_cert_cif_*_100a.cif")))
        if files:
            wl = resolve_wavelength(AnalysisSettings())
            prof, log, _, _ = calibrate_from_standard(load_pattern(files[0]), wl)
            if prof is None:
                raise SystemExit("SRM 660c calibration failed:\n" + "\n".join(log[-10:]))
            out["NIST 660c lab"] = prof
        else:
            print(f"No SRM 660c scan 100a in {srm660c_folder}; using the shipped profile only")
    out["Shipped synthetic"] = InstrumentProfile.load(
        os.path.join(os.path.dirname(HERE), "examples", "SYNTHETIC_LaB6_profile.json"))
    return out


def part_a(profs):
    rows = []
    refl = ceo2_reflections()
    for name, prof in profs.items():
        lo, hi = prof.two_theta_range
        for tt, hkl, _ in refl:
            if not lo <= tt <= hi:
                continue
            G_i, L_i = float(prof.G_at(tt)), float(prof.L_at(tt))
            F_i = float(voigt_fwhm(G_i, L_i))
            for D in SIZES_A:
                L_s = float(size_fwhm_deg(D, tt))
                F_obs = float(voigt_fwhm(G_i, L_i + L_s))
                F_q = float(quadrature(F_obs, F_i))
                rows.append(dict(instrument=name, hkl=hkl, two_theta=round(tt, 3), L_vol_true=D,
                                 G_inst=G_i, L_inst=L_i, inst_lorentz_fraction=L_i / (G_i + L_i),
                                 sample_fwhm_true=L_s, obs_over_inst=F_obs / F_i,
                                 sample_fwhm_quadrature=F_q, sample_fwhm_componentwise=(L_i + L_s) - L_i,
                                 size_ratio_quadrature=L_s / F_q, size_ratio_componentwise=1.0))
    return rows


# ---------------------------------------------------------------------------
def synth_pattern(prof, D, seed, step=0.01, peak_counts=2.0e4, bg=150.0):
    rng = np.random.default_rng(seed)
    tt = np.arange(TT_RANGE[0] - 3, TT_RANGE[1] + 3, step)
    y = np.full_like(tt, bg)
    refl = ceo2_reflections()
    amps = []
    for t, hkl, m in refl:
        th = np.radians(t / 2)
        amps.append(m / (np.sin(th) ** 2 * np.cos(th)) * np.exp(-2 * 0.005 * (np.sin(th) / LAM1) ** 2))
    amps = np.array(amps) / max(amps)
    truth = []
    for (t, hkl, m), a in zip(refl, amps):
        th = np.radians(t / 2)
        G, L = float(prof.G_at(t)), float(prof.L_at(t)) + float(size_fwhm_deg(D, t))
        sig, gam = G / (2 * np.sqrt(2 * np.log(2))), L / 2
        peak = voigt_profile(0.0, sig, gam)
        for pos, r in ((t, 1.0), (2 * np.degrees(np.arcsin(np.sin(th) * LAM2 / LAM1)), R21)):
            y += peak_counts * a * r * voigt_profile(tt - pos, sig, gam) / peak
        truth.append(dict(two_theta=t, hkl=hkl, sample_fwhm_true=float(size_fwhm_deg(D, t))))
    y = rng.poisson(y).astype(float)
    return Pattern(two_theta=tt, intensity=y, path=f"synthetic_CeO2_{D:g}nm_seed{seed}.xy"), truth


def part_b(profs, draws, mc):
    rows, heads = [], []
    for name, prof in profs.items():
        for D in SIZES_B:
            for seed in range(draws):
                pat, truth = synth_pattern(prof, D, seed)
                res = run_analysis(pat, prof, AnalysisSettings(mc_samples=mc))
                it = res.interpretation
                heads.append(dict(instrument=name, L_vol_true=D, seed=seed,
                                  verdict=it.verdict if it else "", headline_size=it.headline_size if it else np.nan))
                for p in res.peaks:
                    tr = min(truth, key=lambda r: abs(r["two_theta"] - p.two_theta))
                    if abs(tr["two_theta"] - p.two_theta) > 0.1 or not p.use or p.resolution_limited:
                        continue
                    F_obs, F_i = float(p.fit.fwhm), float(prof.total_fwhm_at(p.two_theta))
                    F_q = float(quadrature(F_obs, F_i))
                    F_c = float(voigt_fwhm(p.G_s, p.L_s))
                    rows.append(dict(instrument=name, L_vol_true=D, seed=seed, hkl=tr["hkl"],
                                     two_theta=round(p.two_theta, 3), sample_fwhm_true=tr["sample_fwhm_true"],
                                     sample_fwhm_quadrature=F_q, sample_fwhm_componentwise=F_c,
                                     size_ratio_quadrature=tr["sample_fwhm_true"] / F_q,
                                     size_ratio_componentwise=tr["sample_fwhm_true"] / F_c))
                print(f"B {name}, {D:g} nm, draw {seed}: {it.verdict if it else ''}")
    return rows, heads


# ---------------------------------------------------------------------------
def part_c(folder, mc):
    import srm1979 as s
    with open(os.path.join(HERE, "srm1979_certified.json"), encoding="utf-8") as f:
        cert = json.load(f)["certified"]
    rows = []
    for powder in ("15", "60"):
        cmap = {s.key(*s.parse_hkl(c["hkl_nist"])): c for c in cert[powder]}
        for fp in sorted(glob.glob(os.path.join(folder, f"*_{powder}_nm_*.cif"))):
            pat = load_pattern(fp)
            wl = pat.wavelength["ka1"]
            prof = s.profile_11bm(wl)
            st = AnalysisSettings(wavelength="From file", doublet=False, mc_samples=mc,
                                  phases=[{"cif": os.path.join(HERE, f"srm1979_ZnO_{powder}nm.cif"), "name": "ZnO"}],
                                  stacking="auto")
            res = run_analysis(pat, prof, st)
            for p in res.peaks:
                hkl = s.parse_hkl(p.hkl) if p.hkl else None
                if hkl is None or p.status != "single" or p.beta_s <= 0:
                    continue
                F_obs, F_i = float(p.fit.fwhm), float(prof.total_fwhm_at(p.two_theta))
                F_q = float(quadrature(F_obs, F_i))
                F_c = float(voigt_fwhm(p.G_s, p.L_s))
                Lv_c = wl / (p.beta_s * np.cos(p.theta))
                c = cmap.get(s.key(*hkl))
                rows.append(dict(powder=powder, file=os.path.basename(fp), hkl=p.hkl, two_theta=round(p.two_theta, 4),
                                 inst_fwhm=F_i, obs_fwhm=F_obs, sample_fwhm_componentwise=F_c,
                                 sample_fwhm_quadrature=F_q, quadrature_over_componentwise_size=F_c / F_q,
                                 L_vol_componentwise=Lv_c, L_vol_quadrature=Lv_c * F_c / F_q,
                                 cert_L_vol=c["L_vol"] if c else np.nan, cert_L_vol_U=c["L_vol_U"] if c else np.nan))
            print(f"C {powder} nm {os.path.basename(fp)}: {len(res.peaks)} peaks")
    return rows


def summarise_c(rows):
    out = {}
    for powder in ("15", "60"):
        r = [x for x in rows if x["powder"] == powder]
        if not r:
            continue
        keys = sorted({(x["hkl"]) for x in r if np.isfinite(x["cert_L_vol"])})
        within = {"componentwise": 0, "quadrature": 0}
        for k in keys:
            rr = [x for x in r if x["hkl"] == k]
            c, U = rr[0]["cert_L_vol"], rr[0]["cert_L_vol_U"]
            for m in within:
                v = np.nanmean([x[f"L_vol_{m}"] for x in rr])
                within[m] += int(abs(v - c) <= U)
        out[powder] = dict(lines=len(keys),
                           median_size_ratio_quadrature_over_componentwise=float(np.nanmedian(
                               [x["quadrature_over_componentwise_size"] for x in r])),
                           within_certified_U=within)
    return out


# ---------------------------------------------------------------------------
def write_csv(path, rows):
    if not rows:
        return
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()})


def by(rows, keys, field):
    groups = {}
    for r in rows:
        groups.setdefault(tuple(r[k] for k in keys), []).append(r[field])
    return {k: (float(np.nanmin(v)), float(np.nanmedian(v)), float(np.nanmax(v)), len(v)) for k, v in groups.items()}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--srm660c", default=None, help="folder of the unpacked srm_660c_cifs zip")
    ap.add_argument("--srm1979", default=None, help="folder of the unpacked srm_1979_cifs zip")
    ap.add_argument("--draws", type=int, default=3, help="noise draws per size in part B")
    ap.add_argument("--mc", type=int, default=200, help="Monte Carlo draws per analysis")
    ap.add_argument("--out", default=os.path.join(HERE, "results_quadrature"))
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)

    profs = instruments(a.srm660c)
    summary = {"settings": dict(draws=a.draws, mc=a.mc, sizes_a=SIZES_A, sizes_b=SIZES_B,
                                srm660c=bool(a.srm660c), srm1979=bool(a.srm1979)),
               "instruments": {}}
    for name, p in profs.items():
        tt = np.array([25.0, 60.0, 120.0])
        summary["instruments"][name] = dict(
            two_theta=tt.tolist(), G=np.round(p.G_at(tt), 5).tolist(), L=np.round(p.L_at(tt), 5).tolist(),
            total_fwhm=np.round(p.total_fwhm_at(tt), 5).tolist())

    ra = part_a(profs)
    write_csv(os.path.join(a.out, "part_a_exact.csv"), ra)
    summary["part_a"] = {f"{k[0]} | {k[1]:g} nm": dict(zip(("min", "median", "max", "n"), v))
                         for k, v in by(ra, ("instrument", "L_vol_true"), "size_ratio_quadrature").items()}

    rb, heads = part_b(profs, a.draws, a.mc)
    write_csv(os.path.join(a.out, "part_b_fitted_lines.csv"), rb)
    write_csv(os.path.join(a.out, "part_b_headlines.csv"), heads)
    summary["part_b"] = {}
    for m in ("quadrature", "componentwise"):
        for k, v in by(rb, ("instrument", "L_vol_true"), f"size_ratio_{m}").items():
            summary["part_b"].setdefault(f"{k[0]} | {k[1]:g} nm", {})[m] = dict(zip(("min", "median", "max", "n"), v))
    for k, v in by(heads, ("instrument", "L_vol_true"), "headline_size").items():
        summary["part_b"][f"{k[0]} | {k[1]:g} nm"]["volva_headline_L_vol"] = dict(zip(("min", "median", "max", "n"), v))

    if a.srm1979:
        rc = part_c(a.srm1979, a.mc)
        write_csv(os.path.join(a.out, "part_c_srm1979_lines.csv"), rc)
        summary["part_c"] = summarise_c(rc)

    with open(os.path.join(a.out, "summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=1, ensure_ascii=False)
    print(json.dumps(summary, indent=1, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
