"""
End-to-end analysis: pattern + instrument profile + settings -> results.
"""

from __future__ import annotations

import datetime as _dt
from dataclasses import asdict, dataclass, field
from typing import TYPE_CHECKING, Dict, List, Optional

import numpy as np

from . import __version__
from . import constants as C
from .background import auto_half_width, local_noise, noise_sigma, snip
from .correction import CorrectedPeak, correct_peaks
from .wording import count, verb
from .diagnostics import Interpretation, interpret
from .instrument import InstrumentProfile, monochromatic
from .io import LoadError, Pattern
from .methods import MethodResult, run_methods
from .peaks import Candidate, PeakFit, detect_peaks, fit_all

if TYPE_CHECKING:  # indexing imports gemmi, so it is loaded only when a phase is given
    from .indexing import IndexResult  # noqa: F401
    from .stacking import StackingResult  # noqa: F401


@dataclass
class AnalysisSettings:
    wavelength: str = "Cu Ka"          # key of WAVELENGTHS, "From file" or "Custom"
    custom_ka1: float = 0.1540562
    custom_ka2: float = 0.1544390
    custom_ratio: float = 0.5
    doublet: bool = True
    size_convention: str = C.DEFAULT_SIZE_CONVENTION
    k_custom: Optional[float] = None
    bg_half_width: Optional[float] = None      # degrees; None = automatic
    prominence_sigma: float = C.DEFAULT_PROMINENCE_SIGMA
    min_rel_height: float = C.DEFAULT_MIN_REL_HEIGHT
    min_r2: float = C.DEFAULT_MIN_R2
    resolution_ratio: float = C.DEFAULT_RESOLUTION_RATIO
    two_theta_min: Optional[float] = None
    two_theta_max: Optional[float] = None
    mc_samples: int = C.DEFAULT_MC_SAMPLES
    seed: int = C.DEFAULT_SEED
    # Indexing (4.2). Each phase is {"cif": path} or {"cell": [a, b, c, alpha, beta, gamma],
    # "space_group": symbol}, optionally with "name"; the first is the phase analysed.
    phases: List[dict] = field(default_factory=list)
    excluded_ranges: List[List[float]] = field(default_factory=list)   # [[lo, hi], ...] degrees 2θ
    excluded_reasons: List[str] = field(default_factory=list)          # optional, one per range, for the record
    guided: bool = True                # with a phase: fit missed lines at their calculated positions
    stacking: str = "none"             # opt-in: "auto" (model from the space group), "abc", "two-layer" or "none"
    stacking_breadth: str = "total"        # family fit on "total" sample breadths (default), "lorentzian" parts, or "auto"
    # Choices made by hand in the reflections table, kept through a new analysis of the same pattern (#75):
    # [{"two_theta": deg, "use": bool, "hkl": str}, ...], "use" and "hkl" each optional.
    peak_choices: List[dict] = field(default_factory=list)

    @property
    def K(self) -> float:
        if self.k_custom is not None:
            return float(self.k_custom)
        return C.SIZE_CONVENTIONS.get(self.size_convention, 1.0)

    @property
    def size_label(self) -> str:
        if self.k_custom is not None:
            return f"D (K = {self.k_custom:g})"
        return "D_sphere" if "Sphere" in self.size_convention else "L_vol"

    def to_dict(self):
        return asdict(self)

    @classmethod
    def from_dict(cls, d):
        return cls(**{k: v for k, v in d.items() if k in cls.__dataclass_fields__})


def resolve_wavelength(settings: AnalysisSettings, pattern: Optional[Pattern] = None) -> dict:
    if settings.wavelength == "From file":
        if pattern is not None and pattern.wavelength:
            return dict(pattern.wavelength)
        return dict(C.WAVELENGTHS["Cu Ka"])
    if settings.wavelength == "Custom":
        return {"ka1": settings.custom_ka1, "ka2": settings.custom_ka2, "ratio": settings.custom_ratio}
    return dict(C.WAVELENGTHS[settings.wavelength])


@dataclass
class AnalysisResult:
    pattern: Pattern
    settings: AnalysisSettings
    wavelength: dict
    profile: Optional[InstrumentProfile]
    two_theta: np.ndarray = None
    intensity: np.ndarray = None
    background: np.ndarray = None
    bg_half_width: float = 0.0
    noise: float = 0.0
    candidates: List[Candidate] = field(default_factory=list)
    fits: List[PeakFit] = field(default_factory=list)
    peaks: List[CorrectedPeak] = field(default_factory=list)
    methods: Dict[str, MethodResult] = field(default_factory=dict)
    interpretation: Optional[Interpretation] = None
    log: List[str] = field(default_factory=list)
    warnings: List[str] = field(default_factory=list)
    critical: List[str] = field(default_factory=list)
    systematic: dict = field(default_factory=dict)
    indexing: Optional["IndexResult"] = None
    guided: list = field(default_factory=list)      # GuidedAttempt records (4.2)
    stacking: Optional["StackingResult"] = None     # families and fault analysis (4.2)
    timestamp: str = ""
    version: str = __version__


def _effective_doublet(doublet: bool, wl: dict) -> bool:
    return bool(doublet and not monochromatic(wl))


def _compatibility(profile: Optional[InstrumentProfile], wl, settings, pattern, warnings, critical):
    if profile is None:
        return
    pw = profile.wavelength or {}
    if pw and abs(pw.get("ka1", 0) - wl["ka1"]) / wl["ka1"] > C.WAVELENGTH_MATCH_REL:
        critical.append(
            f"The instrument profile was calibrated at λ = {pw.get('ka1'):.5f} nm but the sample uses "
            f"{wl['ka1']:.5f} nm. The profile does not apply to this sample.")
    d_prof = _effective_doublet(profile.doublet, pw or wl)
    d_samp = _effective_doublet(settings.doublet, wl)
    if d_prof != d_samp:
        critical.append(
            f"Kα2 handling differs: the standard was fitted {'with' if d_prof else 'without'} a Kα2 component, "
            f"the sample {'with' if d_samp else 'without'}. Widths are not comparable and a spurious strain or "
            "size error results. Use the same radiation setting for both, or recalibrate.")
    for w in profile.warnings:
        warnings.append(f"Instrument profile: {w}")


def run_analysis(pattern: Pattern, profile: Optional[InstrumentProfile],
                 settings: Optional[AnalysisSettings] = None, progress=None) -> AnalysisResult:
    settings = settings or AnalysisSettings()
    wl = resolve_wavelength(settings, pattern)
    res = AnalysisResult(pattern=pattern, settings=settings, wavelength=wl, profile=profile,
                         timestamp=_dt.datetime.now().isoformat(timespec="seconds"))
    log = res.log
    log.append(f"Völva {__version__}, run {res.timestamp}")
    log.append(f"Sample: {pattern.name}  ({len(pattern.two_theta)} points, step {pattern.step:.4f}°)")
    for k, v in pattern.meta.items():
        if k.startswith("warning"):
            res.warnings.append(v)
        elif k.startswith("note"):
            log.append(v)
    if monochromatic(wl):
        log.append(f"Wavelength: {wl['ka1']:.6f} nm (monochromatic, no Kα2)")
    else:
        log.append(f"Wavelength: Kα1 {wl['ka1']:.6f} nm, Kα2 {wl['ka2']:.6f} nm, ratio {wl['ratio']:.2f}; "
                   f"doublet {'fitted' if settings.doublet else 'not fitted'}")
    if settings.wavelength == "From file" and not pattern.wavelength:
        res.warnings.append("'From file' was selected but this file records no wavelength; Cu Kα was used.")
    _compatibility(profile, wl, settings, pattern, res.warnings, res.critical)

    tt, I = pattern.two_theta, pattern.intensity
    m = np.ones_like(tt, bool)
    if settings.two_theta_min is not None:
        m &= tt >= settings.two_theta_min
    if settings.two_theta_max is not None:
        m &= tt <= settings.two_theta_max
    if m.sum() < 20:
        raise LoadError(f"The 2θ limits leave {count(int(m.sum()), 'point')} of this pattern "
                        f"({tt.min():.2f}–{tt.max():.2f}°): at least 20 are needed.")
    tt, I = tt[m], I[m]
    res.two_theta, res.intensity = tt, I

    if progress:
        progress("Background")
    if settings.bg_half_width is None:
        hw, note = auto_half_width(tt, I)
        log.append(f"Background (SNIP): {note}")
    else:
        hw = float(settings.bg_half_width)
        log.append(f"Background (SNIP): half-width {hw:.2f}° (manual)")
    res.bg_half_width = hw
    res.background = snip(tt, I, hw)
    ysub = I - res.background
    sig_local = local_noise(I, res.background)
    res.noise = float(np.median(sig_local))
    step = float(np.median(np.diff(tt)))
    if profile is not None:
        # a sample peak cannot be much narrower than the instrument makes it
        min_fwhm = lambda t: max(C.MIN_FWHM_FRACTION_OF_INSTRUMENT * float(profile.total_fwhm_at(t)), 1.5 * step)
    else:
        min_fwhm = lambda t: 1.5 * step

    if progress:
        progress("Detecting peaks")
    res.candidates = detect_peaks(tt, ysub, wl, doublet=settings.doublet,
                                  prominence_sigma=settings.prominence_sigma,
                                  min_rel_height=settings.min_rel_height, noise=sig_local, log=log,
                                  min_fwhm=min_fwhm)
    log.append(f"Detected {len(res.candidates)} peaks (net area ≥ {settings.prominence_sigma:g}σ of the local "
               f"counting noise; median σ per point = {res.noise:.1f})")
    if progress:
        progress("Fitting profiles")
    res.fits = fit_all(tt, ysub, res.candidates, wl, doublet=settings.doublet,
                       min_r2=settings.min_r2, noise=sig_local, log=log, min_fwhm=min_fwhm)
    for f in res.fits:
        tag = "" if f.accepted else f"  REJECTED: {f.message}"
        fl = f" [{', '.join(f.flags)}]" if f.flags else ""
        log.append(f"  {f.center:8.3f}°  FWHM {f.fwhm:.4f}°  η {f.eta:.2f}  R² {f.r2:.4f}{fl}{tag}")
    widest = max((f.fwhm for f in res.fits if f.accepted), default=0.0)
    if widest > 0 and hw < C.BG_HALF_WIDTH_WARN * widest:
        res.warnings.append(
            f"Background half-width ({hw:.2f}°) is less than 1.5 × the widest peak FWHM ({widest:.2f}°); "
            "the background may cut into peak tails. Increase it in Settings and compare.")

    if progress:
        progress("Instrument correction")
    res.peaks = correct_peaks(res.fits, wl, profile, resolution_ratio=settings.resolution_ratio,
                              n_mc=settings.mc_samples, seed=settings.seed)
    out = [p for p in res.peaks if "outside_calibrated_range" in p.flags]
    if out and profile is not None:
        lo, hi = profile.two_theta_range
        res.warnings.append(
            f"{count(len(out), 'peak lies', 'peaks lie')} outside the calibrated range {lo:.0f}–{hi:.0f}° "
            f"({', '.join(f'{p.two_theta:.1f}°' for p in out)}); the instrument profile is extrapolated there.")
    if settings.phases or settings.excluded_ranges:
        if progress:
            progress("Indexing")
        _index(res)
        if settings.phases and settings.guided:
            if progress:
                progress("Guided fitting")
            _guided(res, ysub, sig_local, min_fwhm)
    for p in res.peaks:                  # the analysis's own decision, before any choice made by hand
        p.auto_use, p.auto_hkl = p.use, p.hkl
    if settings.peak_choices:
        _apply_choices(res)
    if progress:
        progress("Size/strain methods")
    _run(res)
    return res


def _index(res: AnalysisResult):
    """Assign reflections and phases to the corrected peaks (4.2), and set which are used.

    A phase that cannot be read raises CifError: indexing was asked for, so carrying on without it
    would describe an analysis that was not the one requested."""
    from .indexing import AMBIGUOUS, COMPOSITE, SINGLE, Assignment, IndexResult, exclusion, index_peaks
    s, log = res.settings, res.log
    excluded = [(float(r[0]), float(r[1])) for r in s.excluded_ranges]
    if s.phases:
        from .cif import phase_from_spec
        phases = [phase_from_spec(spec) for spec in s.phases]
        tt = res.two_theta
        pk = [(p.two_theta, p.fit.center_err, p.fit.fwhm) for p in res.peaks]
        ix = index_peaks(pk, phases, res.wavelength["ka1"], (float(tt.min()), float(tt.max())), excluded)
    else:
        ix = IndexResult(phases=[], lines=[], assignments=[exclusion(p.two_theta, excluded) or Assignment(status="")
                                                           for p in res.peaks])
    res.indexing = ix
    for p, a in zip(res.peaks, ix.assignments):
        if not a.status:                    # exclusions only, and this peak is outside them
            continue
        p.status, p.phase, p.index_note = a.status, a.phase, a.note
        p.components, p.two_theta_calc = a.components, a.two_theta_calc
        p.hkl = a.label if a.status in (SINGLE, COMPOSITE, AMBIGUOUS) else ""
        p.use = a.status == SINGLE and a.phase == ix.primary if ix.phases else False
    if ix.phases:
        names = ", ".join(f"{ph.name} ({ph.source}, {ph.space_group})" for ph in ix.phases)
        log.append(f"Indexing against {names}: " + ", ".join(f"{n} {k}" for k, n in ix.counts().items()))
    n_ex = sum(1 for p in res.peaks if p.status == "excluded range")
    if excluded:
        reasons = list(getattr(s, "excluded_reasons", []) or [])
        parts = [f"{min(a, b):g}–{max(a, b):g}°" + (f" ({reasons[i]})" if i < len(reasons) and reasons[i] else "")
                 for i, (a, b) in enumerate(excluded)]
        log.append(f"Excluded ranges {', '.join(parts)}: {count(n_ex, 'peak')} left out")
    for n in ix.notes:
        if f"  {n}" not in log:          # a re-index after guided fitting repeats the phases' own notes
            log.append(f"  {n}")


def _as_bool(v):
    """A 'use' value from a settings file: True, False, or None if it says neither."""
    if isinstance(v, str):
        t = v.strip().lower()
        return True if t in ("true", "yes", "1") else False if t in ("false", "no", "0") else None
    return None if v is None else bool(v)


def _apply_choices(res: AnalysisResult):
    """Apply the choices made by hand in an earlier analysis of this pattern (#75).

    A new analysis refits the pattern and detects its peaks again, so each choice is matched to a fitted peak
    within half that peak's FWHM, one choice to one peak, the closest pairs first. An excluded range wins over
    a choice to use a peak inside it. Matched choices move to the new peak positions, so that they follow small
    shifts. A choice that matches no peak, or whose peak a closer choice took (two earlier peaks now fitted as
    one), is dropped with a warning that gives its position."""
    s, log, pk = res.settings, res.log, list(res.peaks)
    choices = []
    for c in s.peak_choices:
        try:
            t = float(c.get("two_theta"))
        except (TypeError, ValueError):
            continue
        if np.isfinite(t):
            choices.append((t, c))
    pairs = sorted((abs(p.two_theta - t), j, i) for j, (t, _) in enumerate(choices) for i, p in enumerate(pk)
                   if abs(p.two_theta - t) <= 0.5 * p.fit.fwhm)
    match, taken = {}, set()
    for _, j, i in pairs:
        if j not in match and i not in taken:
            match[j] = i
            taken.add(i)
    in_reach = {j for _, j, _ in pairs}
    no_peak = [choices[j][0] for j in range(len(choices)) if j not in in_reach]
    lost = [choices[j][0] for j in sorted(in_reach) if j not in match]
    off, on, lab, overruled, kept = [], [], [], [], []
    for j, i in sorted(match.items(), key=lambda x: pk[x[1]].two_theta):
        c, p = choices[j][1], pk[i]
        want = _as_bool(c.get("use"))
        if want is not None:
            if want and p.status == "excluded range":
                overruled.append(p.two_theta)
            elif want != p.use:
                p.use = want
                (on if want else off).append(p.two_theta)
        if c.get("hkl") is not None and str(c["hkl"]).strip() != p.hkl:
            p.hkl = str(c["hkl"]).strip()
            lab.append(p.two_theta)
        kept.append({**c, "two_theta": round(float(p.two_theta), 4)})
    s.peak_choices = kept
    deg = lambda ts: ", ".join(f"{t:.2f}°" for t in sorted(ts))
    parts = []
    if off:
        parts.append(f"{count(len(off), 'peak')} left out ({deg(off)})")
    if on:
        parts.append(f"{count(len(on), 'peak')} used that the analysis would leave out ({deg(on)})")
    if lab:
        parts.append(f"{count(len(lab), 'label')} typed ({deg(lab)})")
    if parts:
        log.append("Choices made by hand, kept from the earlier analysis: " + "; ".join(parts))
    if overruled:
        log.append(f"A choice to use {deg(overruled)} was overruled: the peak lies in an excluded range")
    if no_peak:
        res.warnings.append(
            f"{count(len(no_peak), 'choice')} made by hand in the reflections table matched no fitted peak in this "
            f"analysis ({deg(no_peak)}) and {verb(len(no_peak), 'was', 'were')} dropped; check the Reflections tab.")
    if lost:
        res.warnings.append(
            f"{count(len(lost), 'choice')} made by hand in the reflections table ({deg(lost)}) fell on a peak that "
            f"a closer choice took, as when two peaks are now fitted as one, and {verb(len(lost), 'was', 'were')} "
            "dropped; check the Reflections tab.")


def _guided(res: AnalysisResult, ysub, noise, min_fwhm):
    """Fit the missed lines of the analysed phase at their calculated positions, then index again."""
    from .guided import guided_fits
    s = res.settings
    res.log.append("Guided fitting of lines that detection missed:")
    fits, res.guided = guided_fits(res.two_theta, ysub, noise, res.indexing, res.peaks, res.wavelength, s,
                                   res.profile, min_fwhm, res.log)
    if not res.guided:
        res.log.append("  none to try")
    if not fits:
        return
    new = correct_peaks(fits, res.wavelength, res.profile, resolution_ratio=s.resolution_ratio,
                        n_mc=s.mc_samples, seed=s.seed + 1)
    res.fits = sorted(res.fits + fits, key=lambda f: f.center)
    res.peaks = sorted(res.peaks + new, key=lambda p: p.two_theta)
    _index(res)


def _run(res: AnalysisResult):
    s = res.settings
    res.methods = run_methods(res.peaks, res.wavelength["ka1"], s.K)
    _systematic(res)
    res.interpretation = interpret(res.methods, res.peaks, res.profile is not None, s.size_label,
                                   setup_critical=res.critical)
    it = res.interpretation
    if res.indexing is not None:
        _indexing_findings(res)
    if res.indexing is not None and res.indexing.phases:
        # after 4.1's interpretation, whose strain verdict decides which breadths the family fit uses
        from .stacking import analyse
        res.stacking = analyse(res)
        if res.stacking is not None:
            st = res.stacking
            res.log.append(f"Stacking model {st.model} for {st.phase} (layer spacing {10 * st.layer_nm:.3f} Å): "
                           f"{len(st.lines)} single lines in {len(st.families)} families, {st.breadth}"
                           + (f"; L_c {st.L_c:.1f} nm, L_ab {st.L_ab:.1f} nm" if st.fit_ok else
                              f"; no family fit ({st.fit_note})"))
            from .faults import apply_verdict
            apply_verdict(res)
    r = res.methods.get(it.headline_key) if it.headline_key else None
    if r is not None and "size_sys" in r.extra and np.isfinite(it.headline_size):
        it.headline_size_sys = r.extra["size_sys"]
        what = "Instrument-parameter" if res.profile is not None and res.profile.is_nominal else "Instrument-calibration"
        extra = f" {what} systematic: ± {r.extra['size_sys']:.1f} nm"
        if it.strain_state == "resolved" and "strain_sys" in r.extra:
            extra += f", ± {100 * r.extra['strain_sys']:.2g} % strain"
        it.headline += extra + "."


def _indexing_findings(res: AnalysisResult):
    ix, it = res.indexing, res.interpretation
    ex = [p for p in res.peaks if p.status == "excluded range"]
    if ix.phases:
        c = ix.counts()
        n_prim = sum(1 for p in res.peaks if p.status == "single" and p.phase == ix.primary)
        used = sum(1 for p in res.peaks if p.use)
        n = len(res.peaks)
        use_txt = ("and all are used" if used == n else "none is used" if used == 0 else
                   f"{used} {verb(used, 'is', 'are')} used")
        if c == {"single": n} and n_prim == n:
            lead = (f"All {n} fitted peaks are single reflections of {ix.primary}" if n > 1 else
                    f"The one fitted peak is a single reflection of {ix.primary}")
            txt = lead + (", and it is used." if n == used == 1 else f"{',' if used == n else ';'} {use_txt}.")
        else:
            single = ("none is a single reflection" if n_prim == 0 else
                      f"{n_prim} {'is a single reflection' if n_prim == 1 else 'are single reflections'}")
            txt = (f"{count(n, 'fitted peak')} indexed against {count(len(ix.phases), 'phase')}: "
                   + ", ".join(f"{v} {k}" for k, v in c.items())
                   + f". Of these, {single} of {ix.primary}; "
                   + ("all are used" if used == n else use_txt) + ".")
        it.add("info", "Indexing", txt)
    if ex:
        it.add("info", "Excluded ranges", "Not used, as asked: " + ", ".join(f"{p.two_theta:.2f}°" for p in ex) + ".")
    comp = [p for p in res.peaks if p.status in ("composite", "ambiguous")]
    if comp:
        it.add("info", "Overlaps",
               "Not used, because one fitted peak holds more than one reflection: "
               + "; ".join(f"{p.two_theta:.2f}° ({p.hkl})" for p in comp) + ".")
    tried = [a for a in res.guided if not a.note.startswith("not tried")]
    if tried:
        got = [f"{a.hkl} ({a.area_sigma:.1f}σ)" for a in tried if a.accepted]
        miss = [a.hkl for a in tried if not a.accepted]
        one = len(tried) == 1
        lines = count(len(tried), ix.primary + ' line', ix.primary + ' lines', start=True)
        where = f"{'its' if one else 'their'} calculated position{'' if one else 's'}"
        if got:
            txt = (f"{lines} missed by detection {verb(len(tried))} fitted at {where}: {', '.join(got)} accepted"
                   + (f"; {', '.join(miss)} not detected." if miss else "."))
        else:
            txt = f"{lines} missed by detection {verb(len(tried))} tried at {where} and not detected: {', '.join(miss)}."
        it.add("info", "Guided fitting",
               txt + f" Guided lines are accepted at {C.GUIDED_AREA_SIGMA:g}σ on the area, because the cell fixes "
                     "their positions.")
    un = [p for p in res.peaks if p.status == "unindexed"]
    if un:
        it.add("warning", "Unindexed peaks",
               f"{count(len(un), 'peak matches', 'peaks match')} no reflection of the phases given: "
               + ", ".join(f"{p.two_theta:.2f}°" for p in un)
               + ". Another phase may be present, or a cell may be wrong.")


def _systematic(res: AnalysisResult):
    """
    Calibration uncertainty is common to all reflections, so it is not captured by
    the spread between reflections or by regression errors. Re-run the correction
    and every method with the instrument profile shifted by ±1σ; half the change is
    the systematic uncertainty. Because an error in the instrument's Gaussian width
    grows with tan θ it can mimic strain, so strain is re-tested against the
    combined statistical and systematic uncertainty.
    """
    res.systematic = {}
    if res.profile is None or not res.fits or not res.peaks:
        return
    from .correction import _ShiftedProfile
    use = {p.two_theta: (p.use, p.hkl) for p in res.peaks}
    runs = {}
    for mode in ("offset", "tilt"):
        for k in (-1.0, 1.0):
            peaks = correct_peaks(res.fits, res.wavelength, _ShiftedProfile(res.profile, k, mode),
                                  resolution_ratio=res.settings.resolution_ratio, n_mc=C.SYSTEMATIC_MC_SAMPLES,
                                  seed=res.settings.seed)
            for q in peaks:
                q.use, q.hkl = use.get(q.two_theta, (True, ""))
            runs[(mode, k)] = run_methods(peaks, res.wavelength["ka1"], res.settings.K)

    def half_diff(key, attr, mode):
        a, b = runs[(mode, -1.0)].get(key), runs[(mode, 1.0)].get(key)
        va, vb = (getattr(a, attr, None) if a else None), (getattr(b, attr, None) if b else None)
        if va is None or vb is None or not np.isfinite(va) or not np.isfinite(vb):
            return None
        return abs(vb - va) / 2

    for key, r in res.methods.items():
        s_sys = [v for v in (half_diff(key, "size_nm", m) for m in ("offset", "tilt")) if v is not None]
        e_sys = [v for v in (half_diff(key, "strain", m) for m in ("offset", "tilt")) if v is not None]
        if s_sys:
            r.extra["size_sys"] = float(max(s_sys))
        if e_sys:
            ss = float(max(e_sys))
            r.extra["strain_sys"] = ss
            if r.strain_significant and r.strain is not None:
                tot = np.sqrt((r.strain_err or 0.0) ** 2 + ss**2)
                if r.strain < C.SIGNIFICANCE_SIGMA * tot:
                    r.strain_significant = False
                    r.strain_upper = float(max(r.strain, 0.0) + C.SIGNIFICANCE_SIGMA * tot)
                    r.warnings.append(
                        f"Strain {100 * r.strain:.3f} % is within the instrument-calibration uncertainty "
                        f"(± {100 * ss:.3f} %); reported as an upper limit.")
        res.systematic[key] = {k2: r.extra[k2] for k2 in ("size_sys", "strain_sys") if k2 in r.extra}


def rerun_methods(res: AnalysisResult, use: Optional[List[bool]] = None,
                  hkl: Optional[List[str]] = None, settings: Optional[AnalysisSettings] = None):
    """Re-run the methods after the user changes peak selection, hkl labels or K."""
    if use is not None:
        for p, u in zip(res.peaks, use):
            p.use = bool(u)
    if hkl is not None:
        for p, h in zip(res.peaks, hkl):
            p.hkl = h
    if settings is not None:
        res.settings = settings
    _run(res)
    return res
