"""
Reports and exports with full provenance.

Every export bundle contains:
  <name>_report.txt    human-readable report
  <name>_peaks.csv     per-reflection data
  <name>_summary.csv   one row per method
  <name>_session.json  everything needed to reproduce the result
  <name>_methods.txt   a Methods paragraph and the citation for the version used
"""

from __future__ import annotations

import csv
import json
import os
import platform

import numpy as np

from . import __version__
from . import constants as C
from .citation import citation, in_text
from .methods import _bound
from .pipeline import AnalysisResult, _effective_doublet, monochromatic
from .faults import CONTROL_TEXT, projection_text, unaffected_text
from .wording import count, verb

LEVEL_MARK = {"critical": "✗✗", "warning": "⚠", "info": "·", "ok": "✓"}


def _f(v, fmt="{:.4f}"):
    if v is None:
        return ""
    try:
        if not np.isfinite(v):
            return ""
    except TypeError:
        return str(v)
    return fmt.format(v)


def provenance(res: AnalysisResult) -> dict:
    import lmfit
    import scipy
    prof = res.profile
    return {
        "software": f"Völva {__version__}",
        "timestamp": res.timestamp,
        "python": platform.python_version(),
        "numpy": np.__version__, "scipy": scipy.__version__, "lmfit": lmfit.__version__,
        "platform": platform.platform(),
        "sample_file": res.pattern.path, "sample_sha256": res.pattern.sha256,
        "instrument_profile": None if prof is None else {
            "name": prof.name, "standard": prof.standard, "source_file": prof.source_file,
            "source_sha256": prof.source_sha256, "created": prof.created,
            "profile_model": prof.profile_model, "note": prof.note,
            **({"f_model": prof.f_model, "FU": prof.FU, "FV": prof.FV, "FW": prof.FW, "f_poly": prof.f_poly,
                "eta_coef": prof.eta_coef} if prof.profile_model == "total" else
               {"g_model": prof.g_model, "l_model": prof.l_model, "U": prof.U, "V": prof.V, "W": prof.W,
                "X": prof.X, "Y": prof.Y})},
        "wavelength_nm": res.wavelength,
        "settings": res.settings.to_dict(),
        "K": res.settings.K,
        "background_half_width_deg": res.bg_half_width,
        "noise_sigma": res.noise,
    }


def _profile_line(res, ip) -> str:
    if not ip:
        return "Instrument profile: NONE (sizes are lower bounds)"
    if res.profile is not None and res.profile.is_nominal:
        return f"Instrument profile: {ip['name']}: nominal parameters, no calibration pattern"
    return f"Instrument profile: {ip['name']} from {ip['source_file']} (SHA-256 {ip['source_sha256'][:16]}…)"


def _wavelength_text(res) -> str:
    wl = res.wavelength
    if monochromatic(wl):
        return f"λ = {wl['ka1']:.6f} nm (monochromatic)"
    return f"λ(Kα1) = {wl['ka1']:.6f} nm; Kα2 {'fitted' if res.settings.doublet else 'not fitted'}"


def _header_lines(res):
    pv = provenance(res)
    ip = pv["instrument_profile"]
    return [
        f"Völva {__version__}: crystallite size and strain analysis",
        f"Run: {res.timestamp}",
        f"Sample: {res.pattern.name}  (SHA-256 {res.pattern.sha256[:16]}…)",
        _profile_line(res, ip),
        f"{_wavelength_text(res)}; K = {res.settings.K:.4g} ({res.settings.size_label}); breadth = integral breadth",
    ]


def text_report(res: AnalysisResult) -> str:
    L = []
    L += _header_lines(res)
    L.append("=" * 78)
    it = res.interpretation
    if it:
        L.append("RESULT")
        if it.verdict:
            L.append(f"  {it.verdict}")
        L.append("  " + it.headline)
        L.append("")
        L.append("WHAT THE METHODS SAY TOGETHER")
        for f in it.findings:
            L.append(f"  {LEVEL_MARK.get(f.level, '·')} {f.topic}: {f.text}")
    if res.warnings:
        L.append("")
        L.append("DATA / SETUP WARNINGS")
        for w in res.warnings:
            L.append(f"  ⚠ {w}")
    L.append("")
    L.append("METHOD COMPARISON")
    L.append(f"  {'Method':<30} {'Size':<26} {'Strain e':<40} {'R²':>6} {'n':>3}")
    for r in res.methods.values():
        r2 = f"{r.r2:.3f}" if r.r2 is not None and np.isfinite(r.r2) else ""
        if not r.success:
            L.append(f"  {r.name:<30} {'— ' + r.message}")
            continue
        note = "  (not used: profile shape undetermined)" if r.extra.get("shape_undetermined") else ""
        L.append(f"  {r.name:<30} {r.size_text():<26} {r.strain_text():<40} {r2:>6} {r.n:>3}{note}")
    L.append("  Size uncertainties: per-reflection methods give the SD between reflections; linear methods give")
    L.append("  the standard error of the regression. Upper limits are 2σ.")
    L.append("")
    L.append("REFLECTIONS")
    L.append(f"  {'2θ':>8} {'hkl':>6} {'use':>4} {'FWHM':>7} {'η':>5} {'G_s':>7} {'L_s':>7} "
             f"{'β/βi':>6} {'Scherrer':>10} {'flags'}")
    K, lam = res.settings.K, res.wavelength["ka1"]
    for p in res.peaks:
        D = K * lam / (p.beta_s * np.cos(p.theta)) if p.beta_s > 0 and not p.resolution_limited else None
        Bd = _bound(p, K, lam)
        Dt = f"{D:.1f}" if D else (f">{Bd:.0f}" if np.isfinite(Bd) else "—")
        L.append(f"  {p.two_theta:8.3f} {p.hkl:>6} {'yes' if p.use else 'no':>4} {p.fit.fwhm:7.4f} "
                 f"{p.fit.eta:5.2f} {p.G_s:7.4f} {p.L_s:7.4f} {p.ratio:6.2f} {Dt:>10} "
                 f"{', '.join(p.flags + p.fit.flags)}")
    if res.indexing is not None:
        ix = res.indexing
        L.append("")
        L.append("INDEXING")
        for ph in ix.phases:
            L.append(f"  {ph.name}: {ph.source}, {ph.space_group}, cell "
                     + ", ".join(f"{v:.5g}" for v in ph.cell))
        for n in ix.notes:
            L.append(f"  {n}")
        L.append(f"  {'2θ':>8} {'status':<15} {'phase':<8} {'hkl':<24} {'Δ2θ':>7}  note")
        for p in res.peaks:
            dd = f"{p.two_theta - p.two_theta_calc:+.3f}" if np.isfinite(p.two_theta_calc) else ""
            L.append(f"  {p.two_theta:8.3f} {p.status:<15} {p.phase:<8} {p.hkl:<24} {dd:>7}  {p.index_note}")
    if res.stacking is not None:
        L += stacking_lines(res)
    L.append("")
    L.append("METHOD NOTES")
    for r in res.methods.values():
        L.append(f"  {r.name}: {r.notes}")
        for w in r.warnings:
            L.append(f"    ⚠ {w}")
    if res.profile is not None:
        L.append("")
        L.append(res.profile.summary())
    L.append("")
    L.append("LOG")
    L += ["  " + s for s in res.log]
    return "\n".join(L)


# Method names as they should read in a Methods section (two-person names take an en dash).
_METHOD_NAMES = {"scherrer": "Scherrer", "single_line": "single-line Voigt", "monshi": "Monshi–Scherrer",
                 "wh": "Williamson–Hall", "voigt_wh": "Voigt Williamson–Hall", "hw": "Halder–Wagner"}
_ALL_METHODS = ("the Scherrer, single-line Voigt (de Keijser et al., 1982), Monshi–Scherrer (Monshi et al., "
                "2012), Williamson–Hall (uniform deformation model), Voigt Williamson–Hall (Langford, 1992) "
                "and Halder–Wagner (1966) methods")


def _range_reason(settings, tt) -> str:
    """The reason the user gave for the excluded range that holds tt, if any."""
    reasons = list(getattr(settings, "excluded_reasons", []) or [])
    for i, r in enumerate(settings.excluded_ranges):
        if min(r[0], r[1]) <= tt <= max(r[0], r[1]):
            return reasons[i] if i < len(reasons) else ""
    return ""


def methods_text(res: AnalysisResult, with_citation: bool = True) -> str:
    """
    A Methods paragraph describing what this analysis did, ready to paste into a
    paper or thesis, with the version and DOI. It describes methods only, never
    results, and every clause follows from the settings and profile actually used.
    """
    s, wl, prof = res.settings, res.wavelength, res.profile
    S = [f"Crystallite size and microstrain were determined from the X-ray diffraction line broadening "
         f"with {in_text(res.version)}."]

    if s.wavelength in C.WAVELENGTHS:
        rad = f"{s.wavelength.replace('Ka', 'Kα')} radiation"
    elif s.wavelength == "From file":
        rad = "the wavelength recorded in the data file"
    else:
        rad = "a user-defined wavelength"
    bg = "set automatically from the peak widths" if s.bg_half_width is None else "set by hand"
    if _effective_doublet(s.doublet, wl):
        S.append(f"Each reflection was fitted as a split pseudo-Voigt Kα1/Kα2 doublet ({rad}; λ(Kα1) = "
                 f"{wl['ka1']:.7f} nm; Kα2/Kα1 intensity ratio {wl['ratio']:g}) above a SNIP background "
                 f"(half-width {res.bg_half_width:.2f}° 2θ, {bg}).")
    else:
        S.append(f"Each reflection was fitted as a single split pseudo-Voigt ({rad}; λ = {wl['ka1']:.7f} nm) "
                 f"above a SNIP background (half-width {res.bg_half_width:.2f}° 2θ, {bg}).")

    if s.two_theta_min is not None or s.two_theta_max is not None:
        lo = s.two_theta_min if s.two_theta_min is not None else float(res.pattern.two_theta.min())
        hi = s.two_theta_max if s.two_theta_max is not None else float(res.pattern.two_theta.max())
        lo, hi = f"{lo:.1f}", f"{hi:.1f}"
        S.append(f"Only data between {lo} and {hi}° 2θ were analysed.")
    used = [p for p in res.peaks if p.use]
    if res.indexing is not None:
        S += _indexing_sentences(res, used)
    elif used:
        t = [p.two_theta for p in used]
        span = f"{min(t):.1f}–{max(t):.1f}° 2θ"
        which = (f"All {len(used)} fitted reflections ({span}) were used" if len(used) == len(res.peaks)
                 else f"Of the {len(res.peaks)} fitted reflections, {len(used)} ({span}) were used")
        S.append(f"{which}; peaks were detected at a net area of at least {s.prominence_sigma:g}σ of the local "
                 "counting noise.")

    if prof is None:
        S.append("No instrument profile was used, so instrumental broadening is included in the sample breadths "
                 "and every size is a lower bound.")
    else:
        if prof.is_nominal:
            name = prof.name.replace(" (", ", ").replace(")", "")      # no brackets inside brackets
            S.append(f"The instrumental contribution was taken from nominal instrument parameters ({name}), "
                     "not from a standard measured with the same optics.")
        else:
            std = (prof.standard if prof.standard and not prof.standard.startswith("Other")
                   else "a line-profile standard")
            S.append(f"The instrumental contribution was determined from {std} measured with the same optics.")
        if prof.profile_model == "total":
            fw = ("a Caglioti function, FWHM² = U tan²θ + V tan θ + W" if prof.f_model == "caglioti"
                  else "a quadratic in 2θ")
            c = list(prof.eta_coef or [])
            eta = "linear in 2θ" if len(c) > 1 and c[1] != 0 else "constant"
            what = ("The instrumental full width at half maximum was described by" if prof.is_nominal else
                    "The full widths at half maximum of its reflections were fitted with")
            S.append(f"{what} {fw}, and the pseudo-Voigt "
                     f"mixing parameter η was taken as {eta}; the instrumental Gaussian and Lorentzian widths at each "
                     "angle were obtained from these by the Thompson–Cox–Hastings relations.")
        else:
            g = "a Caglioti function" if prof.g_model == "caglioti" else "interpolation between the standard's reflections"
            l_ = ("L = X tan θ + Y / cos θ" if prof.l_model == "tan_sec"
                  else "interpolation between the standard's reflections")
            S.append(f"The instrumental Gaussian widths were described by {g} and the Lorentzian widths by {l_}.")
        S.append("Each sample profile was split into Gaussian and Lorentzian widths by the same relations; the "
                 "instrumental Gaussian width was subtracted in quadrature and the Lorentzian width linearly, and a "
                 "sample component was assigned only where the observed width exceeded the instrumental width by "
                 "more than 2σ.")

    if s.k_custom is not None:
        conv = f"Sizes were calculated from integral breadths with K = {s.k_custom:g}"
    elif "Sphere" in s.size_convention:
        conv = "Sizes are sphere diameters, from integral breadths with K = 4/3"
    else:
        conv = "Sizes are volume-weighted column lengths (L_vol), from integral breadths with K = 1"
    S.append(f"{conv}, by {_ALL_METHODS}.")
    if prof is None:
        src = "the peak fits"
    elif prof.is_nominal:
        src = (f"the peak fits and the instrument parameters (an assumed {100 * C.INST_REL_UNC_FLOOR:g} % of the "
               "instrumental Gaussian and Lorentzian widths, which does not cover any difference between the "
               "nominal and the actual instrument)")
    else:
        src = "the peak fits and the instrument calibration"
    unc = f"Uncertainties from {src} were propagated by Monte Carlo ({s.mc_samples} draws, fixed seed)"
    if prof is not None:
        what = "this uncertainty was also treated as systematic" if prof.is_nominal else \
            "the calibration was also treated as a systematic uncertainty"
        unc += (f"; {what}, by "
                "repeating every method with the instrument profile shifted by ±1σ, uniformly and as a tilt in tan θ")
    S.append(unc + ".")

    if res.stacking is not None:
        S += _stacking_sentences(res)
    it = res.interpretation
    if it is not None and it.headline_method == "resolution bound":
        S.append("Where the sample broadening was not resolved, 2σ lower bounds on size are quoted.")
    elif it is not None and (it.headline_key or it.headline_method):
        S.append(f"Values quoted are from the {_METHOD_NAMES.get(it.headline_key, it.headline_method)} analysis.")

    text = " ".join(S)
    if with_citation:
        text += "\n\n" + citation(res.version)
    return text


def _join(items):
    items = list(items)
    if len(items) <= 1:
        return "".join(items)
    return ", ".join(items[:-1]) + " and " + items[-1]


def _indexing_sentences(res: AnalysisResult, used) -> list:
    """What was indexed, which reflections were used, and why the others were not."""
    ix, s = res.indexing, res.settings
    S = []
    det = f"Peaks were detected at a net area of at least {s.prominence_sigma:g}σ of the local counting noise"
    if ix.phases:
        ph = [f"{p.name} ({'from ' + p.source if p.source != 'cell' else 'from its cell'}, space group "
              f"{p.space_group})" for p in ix.phases]
        S.append(f"{det} and indexed against {_join(ph)}.")
        if ix.n_displacement_lines >= C.MIN_DISPLACEMENT_LINES and np.isfinite(ix.displacement):
            S.append(f"A specimen-displacement correction, Δ2θ = p cos θ, was fitted to {ix.n_displacement_lines} "
                     f"reflections (p = {ix.displacement:+.4f} ± {ix.displacement_err:.4f}°).")
        tried = [a for a in res.guided if not a.note.startswith("not tried")]
        if tried:
            got = [a.hkl for a in tried if a.accepted]
            miss = [a.hkl for a in tried if not a.accepted]
            one = len(tried) == 1
            t = (f"{count(len(tried), ix.primary + ' reflection', ix.primary + ' reflections', start=True)} missed "
                 f"by detection {verb(len(tried))} tried at {'its' if one else 'their'} calculated "
                 f"position{'' if one else 's'}, with the centre held within {C.GUIDED_CENTRE_FWHM:g} × the "
                 f"expected FWHM and accepted at an area significance of {C.GUIDED_AREA_SIGMA:g}σ")
            t += f": {_join(got)} accepted" if got else ": none was detected"
            t += f"; {_join(miss)} not detected." if miss and got else "."
            S.append(t)
        if used:
            which = (f"All {len(used)} fitted peaks were used" if len(used) == len(res.peaks) > 1 else
                     "The one fitted peak was used" if len(used) == len(res.peaks) == 1 else
                     f"Of the {count(len(res.peaks), 'fitted peak')}, {len(used)} {verb(len(used))} used")
            S.append(f"{which}: the {ix.primary} reflection{'' if len(used) == 1 else 's'} "
                     + _join([p.hkl for p in used]) + ".")
        else:
            S.append(f"None of the {len(res.peaks)} fitted peaks was used.")
    else:
        S.append(f"{det}.")
        if used:
            t = [p.two_theta for p in used]
            S.append(f"Of the {len(res.peaks)} fitted reflections, {len(used)} ({min(t):.1f}–{max(t):.1f}° 2θ) "
                     "were used.")
        else:
            S.append(f"None of the {len(res.peaks)} fitted reflections was used.")
    why = []
    for p in res.peaks:
        if p.use:
            continue
        if p.status == "composite":
            why.append(f"{p.two_theta:.1f}°, where {p.hkl.replace('+', ', ')} of {p.phase} overlap")
        elif p.status == "ambiguous":
            why.append(f"{p.two_theta:.1f}°, where {p.hkl} overlap")
        elif p.status == "single":
            why.append(f"{p.two_theta:.1f}°, {p.phase} {p.hkl}" + ("" if p.phase != ix.primary else ", deselected"))
        elif p.status == "unindexed":
            why.append(f"{p.two_theta:.1f}°, unindexed")
        elif p.status == "excluded range":
            reason = _range_reason(res.settings, p.two_theta)
            why.append(f"{p.two_theta:.1f}°, in an excluded range" + (f" ({reason})" if reason else ""))
        else:
            why.append(f"{p.two_theta:.1f}°, deselected")
    if why:
        S.append("Not used: " + "; ".join(why) + ".")
    return S


def write_peaks_csv(res: AnalysisResult, path: str):
    K, lam = res.settings.K, res.wavelength["ka1"]
    with open(path, "w", newline="", encoding="utf-8") as f:
        for h in _header_lines(res):
            f.write(f"# {h}\n")
        w = csv.writer(f)
        w.writerow(["two_theta_deg", "two_theta_err_deg", "d_nm", "hkl", "use", "fwhm_deg", "fwhm_err_deg", "eta",
                    "eta_err", "skew", "integral_breadth_obs_deg", "G_obs_deg", "L_obs_deg", "G_inst_deg", "L_inst_deg",
                    "G_sample_deg", "L_sample_deg", "beta_sample_rad", "beta_sample_err_rad",
                    "beta_L_sample_rad", "beta_G_sample_rad", "broadening_ratio", "resolution_limited",
                    "scherrer_size_nm", "scherrer_lower_bound_nm", "group_R2", "group_size", "flags"]
                   + (["phase", "status", "two_theta_calc_deg", "components", "index_note"] if res.indexing else [])
                   + (["family", "fault_factor_F", "phi_deg"] if res.stacking else []))
        fam = {round(r.two_theta, 6): r for r in res.stacking.lines} if res.stacking else {}
        for p in res.peaks:
            rl = p.resolution_limited
            D = K * lam / (p.beta_s * np.cos(p.theta)) if p.beta_s > 0 and not rl else None
            B = _bound(p, K, lam) if rl else None
            w.writerow([_f(p.two_theta), _f(p.fit.center_err, "{:.5f}"), _f(p.d_nm, "{:.6f}"), p.hkl, p.use,
                        _f(p.fit.fwhm, "{:.5f}"), _f(p.fit.fwhm_err, "{:.5f}"), _f(p.fit.eta, "{:.3f}"),
                        _f(p.fit.eta_err, "{:.3f}"), _f(getattr(p.fit, "skew", 0.0), "{:.3f}"),
                        _f(p.beta_obs_deg, "{:.5f}"), _f(p.G_obs, "{:.5f}"),
                        _f(p.L_obs, "{:.5f}"), _f(p.G_inst, "{:.5f}"), _f(p.L_inst, "{:.5f}"),
                        _f(p.G_s, "{:.5f}"), _f(p.L_s, "{:.5f}"), _f(p.beta_s, "{:.6e}"),
                        _f(p.beta_s_err, "{:.3e}"), _f(p.beta_Ls, "{:.6e}"), _f(p.beta_Gs, "{:.6e}"),
                        _f(p.ratio, "{:.3f}"), rl, _f(D, "{:.2f}"), _f(B, "{:.0f}"),
                        _f(p.fit.r2), p.fit.group_size, ";".join(p.flags + p.fit.flags)]
                       + ([p.phase, p.status, _f(p.two_theta_calc, "{:.4f}"),
                           "; ".join(f"{c['phase']} {c['hkl']} {c['two_theta']:.3f}" for c in p.components),
                           p.index_note] if res.indexing else [])
                       + ([fam[round(p.two_theta, 6)].family, _f(fam[round(p.two_theta, 6)].F, "{:.4f}"),
                           _f(fam[round(p.two_theta, 6)].phi_deg, "{:.2f}")] if round(p.two_theta, 6) in fam
                          else ["", "", ""] if res.stacking else []))


def write_summary_csv(res: AnalysisResult, path: str):
    with open(path, "w", newline="", encoding="utf-8") as f:
        for h in _header_lines(res):
            f.write(f"# {h}\n")
        if res.interpretation:
            f.write(f"# Verdict: {res.interpretation.verdict}\n")
            f.write(f"# Headline: {res.interpretation.headline}\n")
        w = csv.writer(f)
        w.writerow(["method", "success", "size_nm", "size_err_nm", "size_lower_bound_nm", "strain_percent",
                    "strain_err_percent", "strain_upper_limit_percent", "strain_resolved", "R2", "n_peaks",
                    "slope", "slope_err", "intercept", "intercept_err", "warnings", "message"])
        for r in res.methods.values():
            pc = lambda v: None if v is None else 100 * v  # noqa: E731
            w.writerow([r.name, r.success, _f(r.size_nm, "{:.2f}"), _f(r.size_err, "{:.2f}"),
                        _f(r.size_bound_nm, "{:.0f}"), _f(pc(r.strain), "{:.4f}"), _f(pc(r.strain_err), "{:.4f}"),
                        _f(pc(r.strain_upper), "{:.4f}"),
                        "" if r.strain_significant is None else r.strain_significant,
                        _f(r.r2), r.n, _f(r.slope, "{:.6e}"), _f(r.slope_err, "{:.3e}"),
                        _f(r.intercept, "{:.6e}"), _f(r.intercept_err, "{:.3e}"),
                        " | ".join(r.warnings), r.message])


def session_dict(res: AnalysisResult) -> dict:
    def clean(v):
        if isinstance(v, (np.floating, float)):
            return None if not np.isfinite(v) else float(v)
        if isinstance(v, (np.integer,)):
            return int(v)
        if isinstance(v, (np.bool_,)):
            return bool(v)
        if isinstance(v, np.ndarray):
            return [clean(x) for x in v.tolist()]
        if isinstance(v, dict):
            return {k: clean(x) for k, x in v.items()}
        if isinstance(v, (list, tuple)):
            return [clean(x) for x in v]
        return v

    it = res.interpretation
    d = {
        "provenance": provenance(res),
        "verdict": it.verdict if it else "",
        "verdict_level": it.verdict_level if it else "",
        "headline": it.headline if it else "",
        "findings": [dict(level=f.level, topic=f.topic, text=f.text) for f in (it.findings if it else [])],
        "warnings": res.warnings,
        "methods": {k: {kk: vv for kk, vv in r.__dict__.items() if kk not in ("plot",)}
                    for k, r in res.methods.items()},
        "peaks": [dict(two_theta=p.two_theta, hkl=p.hkl, use=p.use, fwhm=p.fit.fwhm, fwhm_err=p.fit.fwhm_err,
                       eta=p.fit.eta, eta_err=p.fit.eta_err, skew=getattr(p.fit, "skew", 0.0), r2=p.fit.r2, G_obs=p.G_obs, L_obs=p.L_obs,
                       G_inst=p.G_inst, L_inst=p.L_inst, G_s=p.G_s, L_s=p.L_s, beta_s=p.beta_s,
                       beta_s_err=p.beta_s_err, beta_Ls=p.beta_Ls, beta_Gs=p.beta_Gs, ratio=p.ratio,
                       resolution_limited=p.resolution_limited, flags=p.flags + p.fit.flags)
                  for p in res.peaks],
        "rejected_fits": [dict(two_theta=f.center, reason=f.message, flags=f.flags)
                          for f in res.fits if not f.accepted],
        "instrument_profile_full": res.profile.to_dict() if res.profile else None,
        "log": res.log,
    }
    if res.indexing is not None:
        d["indexing"] = res.indexing.to_dict()
        if res.stacking is not None:
            d["stacking"] = res.stacking.to_dict()
        if res.guided:
            d["indexing"]["guided"] = [dict(hkl=a.hkl, two_theta_calc=round(a.two_theta_calc, 4), accepted=a.accepted,
                                            area_sigma=a.area_sigma, note=a.note) for a in res.guided]
        for row, p in zip(d["peaks"], res.peaks):
            row.update(phase=p.phase, status=p.status, two_theta_calc=p.two_theta_calc, components=p.components,
                       index_note=p.index_note)
    return clean(d)


def write_bundle(res: AnalysisResult, out_dir: str, base: str | None = None, figures: bool = True,
                 dpi: int = 300) -> list:
    os.makedirs(out_dir, exist_ok=True)
    base = base or os.path.splitext(res.pattern.name)[0]
    paths = []
    p = os.path.join(out_dir, f"{base}_report.txt")
    with open(p, "w", encoding="utf-8") as f:
        f.write(text_report(res))
    paths.append(p)
    p = os.path.join(out_dir, f"{base}_peaks.csv")
    write_peaks_csv(res, p)
    paths.append(p)
    p = os.path.join(out_dir, f"{base}_summary.csv")
    write_summary_csv(res, p)
    paths.append(p)
    p = os.path.join(out_dir, f"{base}_session.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(session_dict(res), f, indent=2, ensure_ascii=False)
    paths.append(p)
    if res.stacking is not None:
        p = os.path.join(out_dir, f"{base}_families.csv")
        write_families_csv(res, p)
        paths.append(p)
    p = os.path.join(out_dir, f"{base}_methods.txt")
    with open(p, "w", encoding="utf-8") as f:
        f.write(methods_text(res) + "\n")
    paths.append(p)
    if figures:
        from matplotlib.figure import Figure
        from . import plots
        meta = {"Software": f"Völva {__version__}", "Source": res.pattern.name}
        # the exported pattern keeps the conventional difference curve on the data's scale (#74)
        for name, fn in ([("pattern", lambda fg: plots.plot_pattern(fg, res, residuals="difference")),
                         ("sizes", lambda fg: plots.plot_sizes(fg, res)),
                         ("comparison", lambda fg: plots.plot_comparison(fg, res)),
                         ("wh", lambda fg: plots.plot_linear(fg, res, "wh")),
                         ("voigt_wh", lambda fg: plots.plot_linear(fg, res, "voigt_wh")),
                         ("hw", lambda fg: plots.plot_linear(fg, res, "hw")),
                         ("instrument", lambda fg: plots.plot_instrument(fg, res.profile, res))]
                        + ([("faults", lambda fg: plots.plot_faults(fg, res))] if res.stacking is not None else [])):
            fig = Figure(figsize=(9, 5.5))
            fn(fig)
            p = os.path.join(out_dir, f"{base}_{name}.png")
            fig.savefig(p, dpi=dpi, facecolor="white", metadata=meta)
            paths.append(p)
    return paths


# ------------------------------------------------------------------ stacking (4.2)
def stacking_lines(res: AnalysisResult) -> list:
    """The STACKING section of the text report: families, the family fit and each line."""
    st = res.stacking
    lab = st.size_label
    L = ["", "STACKING AND REFLECTION FAMILIES",
         f"  {st.phase}: {st.model} stacking, a = {10 * st.a_nm:.4f} Å, c = {10 * st.c_nm:.4f} Å, "
         f"layer spacing d = {10 * st.layer_nm:.4f} Å"]
    if res.interpretation is not None and res.interpretation.verdict_level == "critical":
        L.append(f"  FOR DIAGNOSIS ONLY, not to be quoted. {res.interpretation.verdict}.")
    if st.fit_ok:
        what = "isotropic" if st.isotropic else (f"{st.shape}" + (" about c" if st.shape != "cylinder" else ""))
        extra = (", with strain" if st.strain_in_fit else "") + (", with a–c cross strain" if st.cross_in_fit else "")
        L.append(f"  Family fit ({what}{extra}): "
                 f"{lab} along c {st.L_c:.1f} ± {st.L_c_err:.1f} nm, in-plane {st.L_ab:.1f} ± {st.L_ab_err:.1f} nm; "
                 + "; ".join(f"B_rod ({k}) {1000 * v:.2f} ± {1000 * st.B_rod_err[k]:.2f} × 10⁻³ nm⁻¹"
                             for k, v in st.B_rod.items())
                 + (f"; strain e {50 * st.strain_S:.3f} ± {50 * st.strain_S_err:.3f} %" if st.strain_in_fit else "")
                 + (f"; cross strain s {1000 * st.cross_s:.2f} ± {1000 * st.cross_s_err:.2f} × 10⁻³" if st.cross_in_fit
                    else "")
                 + f"; χ² {st.chi2:.1f} for {st.dof} degrees of freedom")
    else:
        L.append(f"  No family fit: {st.fit_note}.")
    for n in st.notes:
        L.append(f"  {n}")
    fr = st.faults
    if fr is not None:
        L.append("  Fault analysis: " + (fr.verdict or "") + (f" ({fr.reason})" if not fr.assessed else ""))
        if fr.assessed:
            L.append(f"    B_rod {1000 * fr.B_rod:.2f} ± {1000 * fr.B_rod_err:.2f} × 10⁻³ nm⁻¹"
                     + (f"; Λ_c {fr.Lambda_c:.1f} ± {fr.Lambda_c_err:.1f} nm" if np.isfinite(fr.Lambda_c) else "")
                     + f"; resolved: {'yes' if fr.resolved else 'no'}")
            for p in fr.probabilities:
                L.append(f"    p ({p.model}) {p.value:.4f} ± {p.err:.4f}, {p.method}"
                         + ("" if p.in_range else ", OUT OF RANGE") + (f"; {p.note}" if p.note else ""))
            for name, t in (("affected lines (projection test)", fr.projection),
                            ("unaffected lines", fr.unaffected)):
                if t.get("tested"):
                    say = (projection_text(fr) if t is fr.projection else unaffected_text(fr))
                    L.append(f"    {say}: χ² {t['chi2']:.1f} for {t['dof']} d.o.f., p = {t['p']:.3g}"
                             f" ({'passed' if t['passed'] else 'FAILED'})")
                else:
                    L.append(f"    {name[0].upper() + name[1:]}: {t.get('note', 'not run')}")
            L.append(f"    {CONTROL_TEXT.get(fr.control.get('status'), 'Control lines: ' + str(fr.control.get('status')))}"
                     + (" (" + ", ".join(f"{a} {b:+.1f}σ" for a, b in fr.control["lines"]) + ")"
                        if fr.control.get('lines') else "")
                     + (f"; {fr.control['note']}" if fr.control.get('note') else ""))
            j = fr.joint
            if j.get("tested"):
                L.append(f"    joint fit (faults and a–c cross strain): Δχ² {j['delta_chi2']:.1f}, p = {j['p']:.2g}; "
                         f"{'separates' if j.get('separates') else 'does not separate'}"
                         + ("; adopted" if j.get("used") else "") + (f"; {j['note']}" if j.get("note") else ""))
            elif j.get("note"):
                L.append(f"    joint fit: {j['note']}")
            if fr.shift:
                L.append(f"    shift test: {fr.shift.get('status')}; {fr.shift.get('note', '')}")
            if fr.parity:
                L.append(f"    parity test: {fr.parity.get('status')}"
                         + (f"; b_even − b_odd = {1000 * fr.parity['difference']:.2f} ± "
                            f"{1000 * fr.parity['difference_err']:.2f} × 10⁻³ nm⁻¹" if 'difference' in fr.parity else ""))
            for h in fr.handover:
                L.append(f"    hand over: {h}")
            for c in getattr(fr, "cautions", []):
                L.append(f"    caution: {c}")
    wl = max([28] + [len(", ".join(f.lines)) for f in st.families])
    wf = max([10] + [len(st.family_fit_text(f)) for f in st.families])
    ww = max([33] + [len(f.wh_text) for f in st.families])
    L.append(f"  {'family':<18} {'lines':<{wl}} {'family fit':<{wf}}  {'Williamson–Hall within the family':<{ww}}  role")
    for f in st.families:
        L.append(f"  {f.family:<18} {', '.join(f.lines):<{wl}} {st.family_fit_text(f):<{wf}}  {f.wh_text:<{ww}}  "
                 f"{st.family_role(f)}")
    L.append(f"  {'2θ':>8} {'hkl':<9} {'family':<18} {'F':>6} {'φ/°':>6} {'β*L/nm⁻¹':>11} {'model':>8} "
             f"{'excess':>9} {'±':>7}  fit")
    for r in st.lines:
        ex = f"{r.excess:+9.4f} {r.excess_err:7.4f}" if np.isfinite(r.excess) else f"{'':>9} {'':>7}"
        md = f"{r.model_size:8.4f}" if np.isfinite(r.model_size) else f"{'':>8}"
        L.append(f"  {r.two_theta:8.3f} {r.label:<9} {r.family:<18} {r.F:6.3f} {r.phi_deg:6.1f} {r.beta_L:11.4f} "
                 f"{md} {ex}  {'yes' if r.in_fit else 'no'}{' (guided)' if r.guided else ''}")
    return L


def write_families_csv(res: AnalysisResult, path: str):
    """One row per family: lines, size, strain and method; then one row per line."""
    st = res.stacking
    with open(path, "w", newline="", encoding="utf-8") as f:
        for h in _header_lines(res):
            f.write(f"# {h}\n")
        f.write(f"# Stacking model: {st.model}; phase {st.phase}; layer spacing {10 * st.layer_nm:.4f} Å\n")
        if res.interpretation is not None:
            f.write(f"# Verdict: {res.interpretation.verdict}\n")
        w = csv.writer(f)
        w.writerow(["family", "lines", "size_nm", "size_err_nm", "size_from", "strain", "strain_err", "method"])
        for s in st.families:
            w.writerow([s.family, " ".join(s.lines), _f(s.size_nm, "{:.2f}"), _f(s.size_err, "{:.2f}"), s.size_what,
                        _f(s.strain, "{:.6f}"), _f(s.strain_err, "{:.6f}"), s.method])
        w.writerow([])
        w.writerow(["two_theta_deg", "hkl", "family", "fault_factor_F", "phi_deg", "dstar_per_nm", "used", "in_fit",
                    "beta_L_per_nm", "beta_L_err_per_nm", "beta_G_per_nm", "beta_G_err_per_nm",
                    "size_model_per_nm", "excess_L_per_nm", "excess_L_err_per_nm", "strain", "strain_err", "guided"])
        for r in st.lines:
            w.writerow([_f(r.two_theta), r.label, r.family, _f(r.F), _f(r.phi_deg, "{:.2f}"), _f(r.dstar, "{:.5f}"),
                        r.used, r.in_fit, _f(r.beta_L, "{:.6f}"), _f(r.beta_L_err, "{:.6f}"),
                        _f(r.beta_G, "{:.6f}"), _f(r.beta_G_err, "{:.6f}"), _f(r.model_size, "{:.6f}"),
                        _f(r.excess, "{:.6f}"), _f(r.excess_err, "{:.6f}"), _f(r.strain, "{:.6f}"),
                        _f(r.strain_err, "{:.6f}"), r.guided])


def _stacking_sentences(res: AnalysisResult) -> list:
    """Methods sentences for the family fit and the fault analysis (methods only, no results)."""
    st = res.stacking
    fams = ", ".join(f"{f.family} ({', '.join(f.lines)})" for f in st.families)
    model = ("ABC stacking (R-3m type)" if st.model == "ABC" else "two-layer stacking (P6₃/mmc type)")
    if st.isotropic:
        size = "an isotropic size (no reflection constrained the in-plane size separately)"
    elif st.shape == "cylinder":
        size = ("a cylindrical crystallite (height along c, volume-weighted column lengths from chord lengths; "
                "Langford & Louër, 1982), chosen over an ellipsoid of revolution about c by the Akaike criterion")
    else:
        size = "an ellipsoid of revolution about c (the uniaxial size model)"
    if st.strain_in_fit:
        size += ", an isotropic strain term proportional to d* (kept by an F-test)"
    fr = st.faults
    joint = fr is not None and fr.joint.get("used")
    if joint:
        ctrl = ("; as the control reflections (h − k = 3n, l ≠ 0) could not separate faulting from an a–c cross "
                "strain, the model was refitted with a cross-strain term proportional to d* sin φ cos φ on every "
                "reflection, the control reflections included, and adopted because cross strain alone was rejected "
                f"(χ² difference, p < {C.JOINT_P:g})")
    elif st.controls_in_fit:
        ctrl = ("; the reflections with h − k = 3n and l ≠ 0 had to be included in the fit, as no hk0 reflection was "
                "available, so none served as a control")
    else:
        ctrl = "; reflections with h − k = 3n and l ≠ 0 were kept out of the fit as controls"
        if fr is not None and fr.control.get("status") == "overturned":
            ctrl += (", and agreed with it, but a further fit with a cross-strain term on every reflection resolved an "
                     "a–c cross strain, so the broadening is not ascribed to faults alone")
    breadths = "total integral breadths" if st.breadth.startswith("total") else "Lorentzian integral breadths"
    S = [f"The {st.phase} reflections were sorted for {model} into families: {fams}.",
         f"The {breadths} of the single reflections were fitted together with {size}, plus a stacking-fault "
         "term proportional to |l|/(c d*) on the reflections with h − k ≠ 3n"
         + (", one per parity of l" if st.model != "ABC" else "")
         + (", added to the Lorentzian part of a Voigt fault-free profile" if st.breadth.startswith("total") else "")
         + ctrl
         + (" (the l = 1 reflections were reported but not fitted)" if st.model == "ABC" else "") + "."]
    if fr is not None and fr.assessed:
        if st.model == "ABC":
            S.append("The fault term was converted into twin and isolated-inversion probabilities with Warren's "
                     "coefficients (Warren, 1969) below a probability of "
                     f"{C.FAULT_FIRST_ORDER_MAX / 2:g}, with a calibration curve from a Hendricks–Teller recursion "
                     f"(Hendricks & Teller, 1942) above {C.FAULT_FIRST_ORDER_MAX:g}, and with the two blended "
                     "linearly between; a shift test compared the positions of the l ≡ 1 and "
                     "l ≡ 2 (mod 3) reflections with those predicted from a cell refined on the unaffected "
                     "reflections.")
        else:
            S.append("The fault terms of the l even and l odd reflections were converted into growth and "
                     "deformation fault probabilities with Warren's first-order relations (Warren, 1969).")
        S.append("The fit was tested by χ² for the reflections affected by faults and for the unaffected "
                 f"reflections (p ≥ {C.PROJECTION_TEST_P:g}), and the control reflections were compared with the "
                 f"size model ({C.CONTROL_AGREEMENT:g}σ).")
    return S
