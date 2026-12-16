"""
Völva against NIST SRM 1979 (ZnO line-profile standard for crystallite size).

The certification data are public: NIST data release mds2-2269,
https://doi.org/10.18434/M32269 (file srm_1979_cifs_20201110a.zip, nine pdCIF
files from APS 11-BM, lambda = 0.41419 Å). They are not in this repository;
download the zip, unpack it anywhere and pass the folder:

    python validation/srm1979.py /path/to/srm_1979_cifs_20201110a [--out DIR]

What is compared (validation/srm1979_certified.json):

* Certified values: <L>area and <L>vol for 22 reflections of each powder, from
  Fourier transforms of the individual 11-BM profiles (Cline et al., 2020,
  J. Res. NIST 125, 125020, Tables 4 and 5). These are apparent values per
  reflection: they include every kind of sample broadening (size, faults,
  strain). Völva's per-line equivalents need no model:
      <L>vol  = lambda / (beta cos theta)      beta  = integral breadth of the sample profile
      <L>area = lambda / (2 beta_L cos theta)  beta_L = its Lorentzian (Cauchy) part
  (Fourier coefficients of a Voigt: A(L) = exp(-2 beta_C L - pi beta_G^2 L^2), so the
  initial slope gives <L>area = 1/(2 beta_C) and the integral gives <L>vol = 1/beta.)
* Information values (not certified): the Warren deformation (alpha) and growth
  (beta) fault probabilities from NIST's TOPAS fits (Table 2), against Völva's
  two-layer fault analysis.

Phase: validation/srm1979_ZnO_15nm.cif and _60nm.cif, NIST's atom sites with the
certified cells. (NIST's own block gives gamma = 90° for this hexagonal cell, which
Völva refuses.)

Instrument profile: the run-specific 11-BM calibration is not in the release, so
the nominal GSAS-II instrument parameters for APS 11-BM at 30 keV are used
(GSAS-II defaultIparms.py, "APS 30keV 11BM": U 1.163, V -0.126, W 0.063 centideg^2,
X = Y = 0). The instrument FWHM is then 0.006-0.010° over the range, against sample
breadths of about 0.2° (15 nm) and 0.03° (60 nm). --inst-scale 0 and 2 test how
much the result depends on it.
"""

from __future__ import annotations

import argparse
import csv
import glob
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

from volva.instrument import InstrumentProfile  # noqa: E402
from volva.io import load_pattern  # noqa: E402
from volva.pipeline import AnalysisSettings, run_analysis  # noqa: E402

LN8 = 8.0 * np.log(2.0)
# GSAS-II defaultIparms.py, 'APS 30keV 11BM' (Gaussian variance, centidegrees^2)
GSAS_11BM = {"U": 1.163, "V": -0.126, "W": 0.063}


def profile_11bm(wl_nm: float, scale: float = 1.0) -> InstrumentProfile:
    """Nominal 11-BM profile as a Völva 'total' profile: FWHM^2 = 8 ln2 sigma^2, eta = 0."""
    f = LN8 * 1e-4 * scale**2
    return InstrumentProfile(
        name=f"APS 11-BM nominal (GSAS-II default){'' if scale == 1 else f' x{scale:g}'}",
        created=time.strftime("%Y-%m-%d"), wavelength={"ka1": wl_nm, "ka2": wl_nm, "ratio": 0.0},
        doublet=False, standard="none (nominal parameters)", profile_model="total", f_model="caglioti",
        FU=GSAS_11BM["U"] * f, FV=GSAS_11BM["V"] * f, FW=GSAS_11BM["W"] * f, eta_coef=[0.0],
        two_theta_range=(1.0, 50.0),
        note="GSAS-II defaultIparms.py, APS 30keV 11BM; not a run-specific calibration.")


def key(h, k, l):
    """Reflections that coincide in a hexagonal powder pattern: (h^2 + hk + k^2, |l|)."""
    return (h * h + h * k + k * k, abs(l))


def parse_hkl(label: str):
    s = label.replace("(", "").replace(")", "").replace(",", " ").strip()
    parts = s.split()
    if len(parts) == 3:
        return tuple(int(p) for p in parts)
    digits = [c for c in s if c.isdigit() or c == "-"]
    out, i = [], 0
    while i < len(digits):
        if digits[i] == "-":
            out.append(-int(digits[i + 1]))
            i += 2
        else:
            out.append(int(digits[i]))
            i += 1
    return tuple(out) if len(out) == 3 else None


def warren_class(h, k, l):
    if (h - k) % 3 == 0 or l == 0:
        return "unaffected"
    return "affected, l even" if l % 2 == 0 else "affected, l odd"


def analyse(path, phase_cif, inst_scale, tt_max, mc):
    pat = load_pattern(path)
    wl = pat.wavelength["ka1"]
    st = AnalysisSettings(wavelength="From file", doublet=False, mc_samples=mc,
                          phases=[{"cif": phase_cif, "name": "ZnO"}], stacking="auto",
                          two_theta_max=tt_max)
    prof = profile_11bm(wl, inst_scale) if inst_scale > 0 else None
    t0 = time.time()
    res = run_analysis(pat, prof, st)
    rows = []
    for p in res.peaks:
        hkl = parse_hkl(p.hkl) if p.hkl else None
        if hkl is None or p.status != "single":
            continue
        c = np.cos(p.theta)
        bs, bl = p.beta_s, p.beta_Ls
        rows.append(dict(key=key(*hkl), hkl=p.hkl, two_theta=p.two_theta, dstar=1.0 / p.d_nm,
                         L_vol=wl / (bs * c) if bs > 0 else np.nan,
                         L_area=wl / (2 * bl * c) if bl > 0 else np.nan,
                         L_vol_err=wl / (bs * c) * p.beta_s_err / bs if bs > 0 else np.nan,
                         L_area_err=wl / (2 * bl * c) * p.beta_Ls_err / bl if bl > 0 else np.nan,
                         eta_s=p.lorentz_fraction, resolution_limited=p.resolution_limited,
                         flags=";".join(p.flags)))
    fr = res.stacking.faults if res.stacking is not None else None
    faults = fr.to_dict() if fr is not None and hasattr(fr, "to_dict") else None
    return dict(file=os.path.basename(path), rows=rows, faults=faults, seconds=time.time() - t0,
                headline=res.interpretation.headline if res.interpretation else "",
                stacking=res.stacking.to_dict() if res.stacking is not None else None,
                warnings=list(res.warnings), critical=list(res.critical))


def summarise(results, cert):
    """Mean over bottles (k = 2 standard error of the mean, as NIST certify) for each certified line."""
    out = []
    for c in cert:
        h, k, l = parse_hkl(c["hkl_nist"])
        kk = key(h, k, l)
        va = [r["L_area"] for res in results for r in res["rows"] if r["key"] == kk]
        vv = [r["L_vol"] for res in results for r in res["rows"] if r["key"] == kk]
        va, vv = np.array(va, float), np.array(vv, float)
        n = int(np.isfinite(vv).sum())

        def m_se(v):
            v = v[np.isfinite(v)]
            if len(v) == 0:
                return np.nan, np.nan
            return float(np.mean(v)), float(2 * np.std(v, ddof=1) / np.sqrt(len(v))) if len(v) > 1 else np.nan

        ma, sa = m_se(va)
        mv, sv = m_se(vv)
        out.append(dict(hkl=f"{h}{k}{l}", hkl_nist=c["hkl_nist"], warren=warren_class(h, k, l), n_bottles=n,
                        L_area=ma, L_area_k2=sa, cert_L_area=c["L_area"], cert_L_area_U=c["L_area_U"],
                        L_vol=mv, L_vol_k2=sv, cert_L_vol=c["L_vol"], cert_L_vol_U=c["L_vol_U"],
                        ratio_area=ma / c["L_area"], ratio_vol=mv / c["L_vol"],
                        within_U_area=abs(ma - c["L_area"]) <= c["L_area_U"],
                        within_U_vol=abs(mv - c["L_vol"]) <= c["L_vol_U"]))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folder")
    ap.add_argument("--out", default=os.path.join(HERE, "results_srm1979"))
    ap.add_argument("--inst-scale", type=float, default=1.0, help="scale on the nominal 11-BM widths (0 = none)")
    ap.add_argument("--tt-max", type=float, default=None, help="upper 2θ limit (degrees)")
    ap.add_argument("--mc", type=int, default=500, help="Monte Carlo draws per analysis")
    ap.add_argument("--only", default=None, help="'15' or '60' to run one powder")
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(HERE, "srm1979_certified.json"), encoding="utf-8") as f:
        ref = json.load(f)
    tag = f"inst{a.inst_scale:g}" + (f"_tt{a.tt_max:g}" if a.tt_max else "")
    settings = dict(vars(a), folder=os.path.basename(os.path.normpath(a.folder)), out=os.path.basename(a.out))
    report = {"settings": settings, "powders": {}}
    for powder in ("15", "60"):
        if a.only and a.only != powder:
            continue
        files = sorted(glob.glob(os.path.join(a.folder, f"*_{powder}_nm_*.cif")))
        if not files:
            print(f"No {powder} nm files in {a.folder}")
            continue
        phase_cif = os.path.join(HERE, f"srm1979_ZnO_{powder}nm.cif")
        results = []
        for fp in files:
            r = analyse(fp, phase_cif, a.inst_scale, a.tt_max, a.mc)
            print(f"{powder} nm {r['file']}: {len(r['rows'])} indexed lines, {r['seconds']:.0f} s; {r['headline']}")
            results.append(r)
        summ = summarise(results, ref["certified"][powder])
        with open(os.path.join(a.out, f"srm1979_{powder}nm_{tag}_lines.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=["file"] + [k for k in results[0]["rows"][0] if k != "key"])
            w.writeheader()
            for r in results:
                for row in r["rows"]:
                    w.writerow({"file": r["file"], **{k: v for k, v in row.items() if k != "key"}})
        with open(os.path.join(a.out, f"srm1979_{powder}nm_{tag}_vs_certified.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(summ[0]))
            w.writeheader()
            w.writerows(summ)
        report["powders"][powder] = {
            "files": [r["file"] for r in results],
            "headlines": [r["headline"] for r in results],
            "faults": [{"verdict": r["faults"].get("verdict_key"),
                        "probabilities": {p["model"]: [p["value"], p["err"]] for p in r["faults"]["probabilities"]},
                        "control": r["faults"].get("control", {}).get("status")} if r["faults"] else None
                       for r in results],
            "stacking": [{k: r["stacking"].get(k) for k in ("shape", "L_c_nm", "L_c_err_nm", "L_ab_nm", "L_ab_err_nm",
                                                             "strain_in_fit", "strain_e", "strain_e_err",
                                                             "base_lorentzian_share")}
                         if r["stacking"] else None for r in results],
            "warnings": [r["warnings"] for r in results],
            "within_U_vol": int(sum(s["within_U_vol"] for s in summ)),
            "within_U_area": int(sum(s["within_U_area"] for s in summ)),
            "n_certified": len(summ),
            "median_ratio_vol": float(np.nanmedian([s["ratio_vol"] for s in summ])),
            "median_ratio_area": float(np.nanmedian([s["ratio_area"] for s in summ])),
        }
        p = report["powders"][powder]
        info = ref["information_11BM"][powder]
        fl = [f for f in p["faults"] if f]
        if fl:
            g = np.array([f["probabilities"].get("persistent", [np.nan])[0] for f in fl])
            d = np.array([f["probabilities"].get("isolated", [np.nan])[0] for f in fl])
            lc = np.array([x["L_c_nm"] for x in p["stacking"] if x])
            la = np.array([x["L_ab_nm"] for x in p["stacking"] if x])
            p["fault_summary"] = dict(verdicts=[f["verdict"] for f in fl],
                                      growth_mean=float(np.mean(g)), growth_sd=float(np.std(g, ddof=1)),
                                      deformation_mean=float(np.mean(d)), deformation_sd=float(np.std(d, ddof=1)),
                                      L_c_mean=float(np.mean(lc)), L_ab_mean=float(np.mean(la)),
                                      nist_growth=info["beta_growth"], nist_deformation=info["alpha_deformation"],
                                      nist_L_vol_sphere=info["L_vol"])
            fs = p["fault_summary"]
            print(f"{powder} nm faults: verdicts {sorted(set(fs['verdicts']))}; growth {fs['growth_mean']:.4f} "
                  f"(sd {fs['growth_sd']:.4f}; NIST {fs['nist_growth']}), deformation {fs['deformation_mean']:.4f} "
                  f"(sd {fs['deformation_sd']:.4f}; NIST {fs['nist_deformation']}); L_c {fs['L_c_mean']:.1f}, "
                  f"L_ab {fs['L_ab_mean']:.1f} nm (NIST sphere-model <L>vol {fs['nist_L_vol_sphere']})")
        print(f"{powder} nm: <L>vol within certified U for {p['within_U_vol']}/{p['n_certified']} lines "
              f"(median ratio {p['median_ratio_vol']:.3f}); <L>area {p['within_U_area']}/{p['n_certified']} "
              f"(median ratio {p['median_ratio_area']:.3f})")
    with open(os.path.join(a.out, f"srm1979_{tag}_summary.json"), "w", encoding="utf-8") as f:
        json.dump(report, f, indent=1, default=float)


if __name__ == "__main__":
    main()
