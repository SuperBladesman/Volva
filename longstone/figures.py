"""
Figures ready for a journal: the plots of plots.py redrawn at the printed width, with a legend and the source
data for each.

What changes between the screen and print, and why:

- drawn at the column width of the chosen publisher, so that 8 pt text is 8 pt on the page;
- Arial or Helvetica, embedded as TrueType (Type 42), so that the labels in a PDF stay editable text;
- no gridlines, titles or boxes of results on the plot: those go in the legend (Nature, IUCr);
- panel letters in the publisher's form; lines between 0.5 and 1 pt;
- colours: Crameri's batlowS colours with at least 3:1 contrast on white, always with a marker shape or line
  style as well, so that the figure also works in greyscale; the fitted profile is vik's dark red;
- the legend says what the symbols, error bars and bands are, and gives n, without naming colours (IUCr);
- a CSV file holds the numbers plotted (Nature asks for source data).

Sizes and text come from the publishers' own pages (SPECS, with the address of each). They are the publishers'
general rules: read the journal's own guide too.
"""

from __future__ import annotations

import csv
import os
import re
from contextlib import contextmanager
from dataclasses import dataclass
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np

from . import __version__, plots

MM = 25.4
FONTS = ["Arial", "Helvetica", "Liberation Sans", "Nimbus Sans", "DejaVu Sans"]
LINE_PT = (0.5, 1.0)
DPI = 600


@dataclass(frozen=True)
class Spec:
    name: str
    single_mm: float
    double_mm: float
    label_pt: float
    text_pt: float
    letter: str                   # the form of a panel letter
    source: str


SPECS: Dict[str, Spec] = {
    # 90 and 180 mm at 8 pt: still at least 7 pt if an 83 mm column reduces it
    "general": Spec("General (90 and 180 mm)", 90.0, 180.0, 8.0, 8.0, "(a)", ""),
    "nature": Spec("Nature Portfolio", 89.0, 180.0, 7.0, 7.0, "a",
                   "https://research-figure-guide.nature.com/figures/preparing-figures-our-specifications"),
    "rsc": Spec("Royal Society of Chemistry", 83.0, 171.0, 8.0, 7.0, "(a)",
                "https://www.rsc.org/journals-books-databases/author-and-reviewer-hub/authors-information/"
                "prepare-and-format/figures-graphics-images"),
    "acs": Spec("American Chemical Society", 82.5, 177.8, 8.0, 7.0, "(a)",
                "https://researcher-resources.acs.org/publish/author_guidelines"),
    "iucr": Spec("IUCr journals", 88.5, 180.0, 8.0, 8.0, "(a)",
                 "https://journals.iucr.org/services/help/artwork/guide.html"),
    "elsevier": Spec("Elsevier", 90.0, 190.0, 8.0, 7.0, "(a)",
                     "https://www.elsevier.com/authors/policies-and-guidelines/artwork-and-media-instructions/"
                     "artwork-sizing"),
}
DEFAULT = "general"
FORMATS = {"pdf": "PDF (vector, text stays editable)", "tiff": "TIFF (600 dpi)", "png": "PNG (600 dpi)",
           "svg": "SVG (vector)", "eps": "EPS (vector)"}


def rc() -> dict:
    return {"font.family": "sans-serif", "font.sans-serif": FONTS, "mathtext.fontset": "custom", "mathtext.rm": "sans",
            "mathtext.it": "sans:italic", "mathtext.bf": "sans:bold", "mathtext.default": "it", "pdf.fonttype": 42,
            "ps.fonttype": 42, "svg.fonttype": "none", "axes.formatter.useoffset": False}


@contextmanager
def print_fonts():
    import matplotlib
    with matplotlib.rc_context(rc()):
        yield


# ------------------------------------------------------------------ what each figure shows
# Each clause is written only when the thing it describes is drawn.
SU = "one standard uncertainty"


def _n(k, one, many=None):
    return f"{k} {one if k == 1 else (many or one + 's')}"


def _propagated(res):
    return (f"{SU}, propagated by Monte Carlo from the fit of each reflection"
            + (" and the instrument calibration" if res.profile is not None else ""))


def _breadths(res):
    return "sample integral breadths" if res.profile is not None else "observed integral breadths"


def _uncorrected(res):
    return ("" if res.profile is not None else
            " No instrument profile was used: the breadths include the instrument's, so sizes are lower bounds.")


def _indexed(res):
    return (" Indices are given where there is room; the source data has them all."
            if any(p.hkl for p in res.peaks) else "")


def _size(res):
    s = res.settings
    return {"L_vol": "volume-weighted column length, L_vol",
            "D_sphere": "diameter of a sphere, D_sphere, 4/3 of the volume-weighted column length"}.get(
                s.size_label, f"D = Kλ/(β cos θ), with K = {s.K:g}")


def _spread(n):
    return "mean ± standard deviation between reflections" if n > 1 else f"± {SU} of its one reflection"


def _has_sizes(res):
    sch, sl = res.methods.get("scherrer"), res.methods.get("single_line")
    return bool((sch and sch.plot) or plots.size_bounds(res)[0] or (sl and sl.plot.get("x")))


def _cap_pattern(res):
    unused = {id(p.fit) for p in res.peaks if not p.use and not p.resolution_limited}
    used = [p for p in res.peaks if p.use and not p.resolution_limited]
    t = (f"Powder diffraction pattern of {res.pattern.name}. Solid dark line, data; dashed line, background")
    if res.fits:
        t += ("; heavier line over the peaks, fitted profiles; lower line, difference (observed − calculated) on the "
              "same scale, offset for clarity")
    marks = []
    if used:
        marks.append(f"upright ticks, the {_n(len(used), 'reflection')} used in the analysis")
    if any(f.accepted and id(f) in unused for f in res.fits):
        marks.append("shorter ticks, reflections fitted but not used")
    if any(p.resolution_limited for p in res.peaks):
        marks.append("stars, reflections too narrow to measure against the instrument")
    if any(not f.accepted for f in res.fits):
        marks.append("crosses, fits rejected")
    if getattr(res, "stacking", None) is not None and res.stacking.all_lines:
        marks.append("the row of symbols above these, calculated positions by reflection family, as keyed")
    elif getattr(res, "indexing", None) is not None and res.indexing.lines:
        marks.append("the row of ticks above these, calculated positions of the first phase")
    t += ". " + ("Marks above the pattern: " + "; ".join(marks) + "." if marks else "No reflections were fitted.")
    if plots.fit_owner(res, res.two_theta)[1].any():
        t += " Where the ranges of two fits overlap, the one with the nearer reflection is drawn."
    return t


def _cap_sizes(res):
    sch, sl = res.methods.get("scherrer"), res.methods.get("single_line")
    strain = bool(sl and sl.plot.get("xs"))
    a = []
    if sch and sch.plot:
        a.append("filled circles, Scherrer equation, with all the "
                 + ("sample" if res.profile is not None else "observed") + " broadening taken as size")
    if plots.size_bounds(res)[0]:
        a.append("triangles, lower bounds for reflections at the resolution limit")
    if sl and sl.plot.get("x"):
        a.append("open squares, single-line Voigt analysis, from the Lorentzian part of each breadth, drawn 0.3° to "
                 "the right for clarity")
    if sch and sch.plot and sch.size_nm:
        a.append(f"dotted line, Scherrer mean ({sch.size_text()}, {_spread(sch.n)}, n = {sch.n})")
    t = (f"Crystallite size ({_size(res)})" + (" and strain" if strain else "")
         + f" of each reflection against 2θ. " + ("(a) Size: " if strain else "Symbols: ") + "; ".join(a) + ".")
    t += " (b) Diamonds, strain e from the Gaussian part of each breadth." if strain else ""
    if (sch and sch.plot) or (sl and sl.plot.get("x")):
        t += f" Error bars are {_propagated(res)}."
    return t + _indexed(res) + _uncorrected(res)


_ASSUME = {"monshi": "Monshi–Scherrer plot", "wh": "Williamson–Hall plot (uniform deformation model)",
           "voigt_wh": "Voigt Williamson–Hall plot", "hw": "Halder–Wagner plot"}


def _cap_linear(key):
    def f(res):
        r = res.methods[key]
        n = len(r.plot["x"])
        t = f"{_ASSUME[key]} for {_n(n, 'reflection')}."
        if key == "voigt_wh":
            t += (f" Filled circles and solid line, Lorentzian part of the {_breadths(res)}, whose intercept gives the "
                  "size; open squares and dashed line, Gaussian part, whose slope gives the strain.")
        else:
            t += f" Circles, {_breadths(res)}; line, linear fit."
        if n > 2:
            t += " The band is the 95 % confidence interval of an ordinary least-squares line."
        out = [f"size {r.size_text()}"]
        if key == "monshi":
            out.append(f"slope {r.slope:.3f} ± {r.slope_err:.3f} (1 for broadening by size alone)")
        else:
            out.append(f"strain e {r.strain_text()}")
        if r.r2 is not None and np.isfinite(r.r2) and key != "voigt_wh":
            out.append(f"R² = {r.r2:.3f}")
        t += f" Result: {'; '.join(out)}; ± is {SU} of the fit. Error bars are {_propagated(res)}."
        for w in r.warnings[:2]:
            t += f" Note: {w.rstrip('.')}."
        return t + _indexed(res) + _uncorrected(res)
    return f


def _cap_comparison(res):
    ms = list(res.methods.values())
    if any(r.strain is not None or r.strain_upper is not None for r in ms):
        t = f"Comparison of the methods: (a) size ({_size(res)}) and (b) strain e."
    else:
        t = f"Comparison of the methods: size ({_size(res)})."
    if any(r.size_nm is not None for r in ms):
        t += " Circles and squares, measured values."
    if any(r.size_nm is None and r.size_bound_nm for r in ms):
        t += " Arrowheads are lower bounds on size."
    if any(r.strain_significant is False and r.strain_upper is not None and r.strain_upper > 1e-7 for r in ms):
        t += " Bars without a symbol run from zero to the upper limit where strain is not resolved."
    head, what = plots.headline_line(res)
    if head is not None:
        t += f" Dashed line, {what} ({head:.1f} nm)."
    it = res.interpretation
    if it is not None and it.strain_state == "resolved" and "scherrer" in res.methods:
        t += " Strain is present, so the Scherrer size is a lower bound."
    per = [r for r in ms if r.kind == "per_peak" and r.size_nm is not None]
    if per:
        t += (" Error bars: for the Scherrer and single-line methods, "
              + ("the standard deviation between reflections" if min(r.n for r in per) > 1
                 else f"{SU} of the one reflection"))
        t += f"; for the others, {SU} of the fit." if any(r.kind != "per_peak" and r.size_nm is not None for r in ms) else "."
    elif any(r.size_nm is not None for r in ms):
        t += f" Error bars are {SU} of the fit."
    ns = sorted({r.n for r in ms if r.n})
    if ns:
        t += f" n = {ns[0]}" + (f" to {ns[-1]}" if len(ns) > 1 else "") + (" reflection." if ns == [1] else " reflections.")
    return t + _uncorrected(res)


def _cap_instrument(res):
    p = res.profile
    n = sum(1 for q in p.peaks if q.get("used", True))
    t = (f"Instrument profile from {p.name or 'the line-profile standard'}. (a) Breadths: open circles, FWHM of the "
         "standard's reflections; solid line, fitted total FWHM; dash-dotted and dashed lines, its Gaussian and "
         "Lorentzian parts")
    if n < len(p.peaks):
        t += "; crosses, reflections left out of the fit"
    t += "; triangles, FWHM of the sample" if res.peaks else ""
    t += ". (b) Peak shape: circles and line, Lorentzian fraction η, measured and modelled"
    if p.peaks and "skew" in p.peaks[0]:
        t += "; squares, asymmetry"
    if p.peaks and "eta_err" in p.peaks[0]:
        t += f". Error bars are {SU} of each fit, taken as at least 0.02"
    t += ". Shading marks the calibrated range"
    if res.peaks:
        near = plots.near_limit(res)
        t += ". (c) Ratio of the observed breadth to the instrument's for each sample reflection: circles"
        t += "; triangles, at or near the resolution limit" if near.any() else ""
        t += f"; dashed line, that limit ({res.settings.resolution_ratio:g})"
    return t + f". n = {_n(n, 'reflection')} of the standard."


def _cap_faults(res):
    st = res.stacking
    what = "Total sample breadth" if st.breadth.startswith("total") else "Lorentzian part of the sample breadth"
    t = (f"Stacking-fault analysis of {st.phase} ({st.model} stacking). (a) The Lorentzian breadth that, added to the "
         "fault-free profile, gives each line's breadth, against F = |l|/(c d*); faulting puts the affected lines on a "
         "line through the origin")
    if getattr(st, "cross_in_fit", False):
        t += ". The cross-strain term of the fit has been taken off each point"
    if st.fit_ok and st.B_rod:
        t += f"; lines and bands, fitted slopes ± {SU}"
    t += f". (b) {what} against φ, the angle between d* and c*"
    if st.fit_ok:
        t += f"; line, the size term ({st.shape})"
        if st.strain_in_fit:
            t += "; diagonal crosses, the fault-free model, size and strain, at each line in the fit"
    t += ". Symbols show the reflection families as keyed"
    if any(not r.in_fit for r in st.lines):
        t += "; open symbols, and any reflection keyed by a plain cross, may be left out of the fit: see the source data"
    return t + (f". Error bars are {SU}: in (b) from the Monte Carlo spread of each breadth, in (a) with the "
                f"uncertainty of the fault-free model added. n = {_n(sum(1 for r in st.lines if r.in_fit), 'line')} "
                "fitted. Indices are given where there is room; the source data has them all.")


# ------------------------------------------------------------------ the numbers plotted
def _data_pattern(res):
    diff = np.full(len(res.two_theta), np.nan)
    calc = np.full(len(res.two_theta), np.nan)
    owner = plots.fit_owner(res, res.two_theta)[0]
    for f in {g.group_id: g for g in res.fits if g.residual is not None}.values():
        i = np.searchsorted(res.two_theta, np.asarray(f.data_x, float) - 1e-9)
        ok = i < len(diff)
        ok[ok] = owner[i[ok]] == f.group_id
        d = -np.asarray(f.residual, float)
        diff[i[ok]] = d[ok]
        calc[i[ok]] = np.asarray(res.intensity, float)[i[ok]] - d[ok]
    return (["two_theta_deg", "intensity_counts", "background_counts", "calculated_counts", "difference_counts"],
            zip(res.two_theta, res.intensity, res.background, calc, diff))


def _hkl_at(res, x):
    """The indices of the reflection at this 2θ."""
    return next((p.hkl or "" for p in res.peaks if abs(p.two_theta - x) < 1e-6), "")


def _data_sizes(res):
    rows = []
    sch, sl = res.methods.get("scherrer"), res.methods.get("single_line")
    if sch and sch.plot:
        rows += [["scherrer_size_nm", x, y, e] for x, y, e in zip(sch.plot["x"], sch.plot["y"], sch.plot["yerr"])]
    rows += [["scherrer_lower_bound_nm", x, y, ""] for x, y in zip(*plots.size_bounds(res))]
    if sl and sl.plot:
        rows += [["single_line_size_nm", x, y, e] for x, y, e in
                 zip(sl.plot.get("x", []), sl.plot.get("y", []), sl.plot.get("yerr", []))]
        rows += [["single_line_strain_percent", x, y, e] for x, y, e in
                 zip(sl.plot.get("xs", []), sl.plot.get("ys", []), sl.plot.get("yserr", []))]
    return (["quantity", "two_theta_deg", "value", "standard_uncertainty", "hkl"],
            [r + [_hkl_at(res, r[1])] for r in rows])


def _data_linear(key):
    def f(res):
        p = res.methods[key].plot
        n = len(p["x"])
        err = p.get("yerr") if p.get("yerr") is not None else [""] * n
        peaks = [q for q in res.peaks if q.use and not q.resolution_limited and q.beta_s > 0]
        hkl = [q.hkl or "" for q in peaks] if len(peaks) == n else [""] * n
        if key == "voigt_wh":
            return ([f"x ({p['xlabel']})", f"lorentzian ({p['ylabel']})", "lorentzian_standard_uncertainty",
                     f"gaussian ({p['ylabel']})", "gaussian_standard_uncertainty", "hkl"],
                    zip(p["x"], p["y"], err, p["y2"], p["y2err"], hkl))
        return ([f"x ({p['xlabel']})", f"y ({p['ylabel']})", "standard_uncertainty", "hkl"],
                zip(p["x"], p["y"], err, hkl))
    return f


def _data_comparison(res):
    def pc(v):
        return "" if v is None else 100 * v
    return (["method", "size_nm", "size_error_nm", "size_lower_bound_nm", "strain_percent", "strain_error_percent",
             "strain_upper_limit_percent", "n"],
            [[r.name, r.size_nm, r.size_err, r.size_bound_nm, pc(r.strain), pc(r.strain_err), pc(r.strain_upper), r.n]
             for r in res.methods.values()])


def _data_instrument(res):
    from .profiles import compose
    p = res.profile

    def one(v):
        return float(np.atleast_1d(v)[0])

    def total(q):
        if "fwhm" in q:
            return q["fwhm"], q["eta"]
        return tuple(one(v) for v in compose(q["G"], q["L"]))
    rows = [["standard", q.get("two_theta"), *[total(q)[0], "", "", total(q)[1]], q.get("eta_err", ""),
             q.get("skew", ""), "", q.get("used", True)] for q in p.peaks]
    lo, hi = p.two_theta_range
    for x in np.linspace(max(5, lo - 10), min(165, hi + 10), 300):           # as plotted
        G, L = one(p.G_at(x)), one(p.L_at(x))
        F, E = ((one(p.fwhm_at(x)), one(p.eta_at(x))) if p.profile_model == "total"
                else tuple(one(v) for v in compose(G, L)))
        rows.append(["model", x, F, G, L, E, "", "", "", ""])
    rows += [["sample", q.two_theta, one(compose(q.G_obs, q.L_obs)[0]), "", "", "", "", "", q.ratio, q.use]
             for q in res.peaks]
    return (["series", "two_theta_deg", "fwhm_deg", "gaussian_part_deg", "lorentzian_part_deg", "eta",
             "eta_standard_uncertainty", "skew", "breadth_over_instrument", "used"], rows)


def _data_faults(res):
    st = res.stacking
    b = "total_breadth" if st.breadth.startswith("total") else "lorentzian_breadth"
    return (["line", "family", "in_fit", "F", "excess_lorentzian_breadth_per_nm", "excess_standard_uncertainty", "phi_deg",
             f"{b}_per_nm", f"{b}_standard_uncertainty", "fault_free_model_per_nm"],
            [[r.label, r.family, r.in_fit, r.F, r.excess - getattr(r, "cross", 0.0), r.excess_err, r.phi_deg, r.beta_L,
              r.beta_L_err, getattr(r, "model_size", "")] for r in st.lines])


@dataclass(frozen=True)
class Plot:
    draw: Callable
    caption: Callable
    data: Callable
    width: str
    height_mm: float              # at 90 mm (single) or 180 mm (double); scaled with the width
    available: Callable = lambda res: True


def _has(key):
    return lambda res: key in res.methods and res.methods[key].success and bool(res.methods[key].plot)


FIGURES: Dict[str, Plot] = {
    "pattern": Plot(lambda f, r: plots.plot_pattern(f, r, residuals="difference"), _cap_pattern, _data_pattern,
                    "double", 95, lambda r: True),
    "sizes": Plot(plots.plot_sizes, _cap_sizes, _data_sizes, "single", 92, _has_sizes),
    "comparison": Plot(plots.plot_comparison, _cap_comparison, _data_comparison, "double", 75, lambda r: bool(r.methods)),
    **{k: Plot(lambda f, r, k=k: plots.plot_linear(f, r, k), _cap_linear(k), _data_linear(k), "single", 70, _has(k))
       for k in ("monshi", "wh", "voigt_wh", "hw")},
    "instrument": Plot(lambda f, r: plots.plot_instrument(f, r.profile, r), _cap_instrument, _data_instrument, "double", 72,
                       lambda r: r.profile is not None),
    "faults": Plot(plots.plot_faults, _cap_faults, _data_faults, "double", 80,
                   lambda r: getattr(r, "stacking", None) is not None and bool(r.stacking.lines)),
}


# ------------------------------------------------------------------ screen plot -> printed figure
_MATH = re.compile(r"(\\mathrm\{[^}]*\}|\\[A-Za-z]+)|([0-9().]+|-(?=[0-9]))")


def upright(text: str) -> str:
    """Numbers and brackets upright inside mathtext, where only symbols for quantities are italic."""
    parts = re.split(r"(?<!\\)\$", text)
    for i in range(1, len(parts), 2):
        parts[i] = _MATH.sub(lambda m: m.group(1) or "{\\mathrm{%s}}" % m.group(2), parts[i])
    return "$".join(parts)


def to_print(fig, spec: Spec, letters: bool = True) -> None:
    """Restyle a figure drawn by plots.py for the page. Call within print_fonts()."""
    from matplotlib.lines import Line2D
    from matplotlib.text import Annotation, Text
    fig.set_facecolor("white")
    axes = [a for a in fig.axes if a.get_visible()]
    for ax in axes:
        ax.grid(False)
        if letters:
            ax.set_title("", loc="left")
        else:
            ax.title.set_fontsize(spec.text_pt)
            ax._left_title.set_fontsize(spec.text_pt)
        for t in list(ax.texts):
            if t.get_gid() == "note":
                t.remove()
                continue
            t.set_fontsize(spec.text_pt)
            t.set_color(plots.INK)
            if isinstance(t, Annotation):
                t.set_annotation_clip(True)
        ax.tick_params(labelsize=spec.text_pt, width=LINE_PT[0], length=2.5, colors=plots.INK)
        for axis in (ax.xaxis, ax.yaxis):
            axis.label.set_fontsize(spec.label_pt)
            axis.label.set_color(plots.INK)
            axis.offsetText.set_fontsize(spec.text_pt)
        for s in ax.spines.values():
            s.set_linewidth(LINE_PT[0])
            s.set_color(plots.INK)
        leg = ax.get_legend()
        handles = leg.findobj(Line2D) if leg is not None else []
        for line in list(ax.lines) + handles:
            line.set_linewidth(min(LINE_PT[1], max(LINE_PT[0], line.get_linewidth())))
            line.set_markersize(0.62 * line.get_markersize())
            line.set_markeredgewidth(min(LINE_PT[1], max(LINE_PT[0], line.get_markeredgewidth())))
        for c in ax.collections:
            lw = c.get_linewidth()
            if len(np.atleast_1d(lw)) and np.max(lw) > 0:
                c.set_linewidth([min(LINE_PT[1], max(LINE_PT[0], float(v))) for v in np.atleast_1d(lw)])
            if hasattr(c, "set_sizes") and hasattr(c, "get_offsets") and len(c.get_sizes()):
                c.set_sizes(0.4 * np.asarray(c.get_sizes()))
        if leg is not None:
            for t in leg.get_texts():
                t.set_fontsize(spec.text_pt)
                t.set_color(plots.INK)
        ax.get_gridspec().update(wspace=None, hspace=None)
    for t in fig.findobj(Text):
        if "$" in t.get_text():
            t.set_text(upright(t.get_text()))
    fig.set_layout_engine("constrained", w_pad=0.03, h_pad=0.03, wspace=0.03, hspace=0.03)
    if letters and len(axes) > 1:
        for ax, k in zip(axes, "abcdefgh"):
            ax.set_title(spec.letter.replace("a", k), loc="left", fontsize=8 if spec.text_pt <= 7 and spec.letter == "a"
                         else spec.label_pt + 0.5, fontweight="bold", color=plots.INK, pad=3)


def size_mm(name: str, spec: Spec, width: Optional[str] = None) -> Tuple[float, float]:
    p = FIGURES.get(name)
    natural = p.width if p else "double"
    width = width or natural
    w = spec.single_mm if width == "single" else spec.double_mm
    h = (p.height_mm if p else 110.0) * w / (90.0 if natural == "single" else 180.0)
    if width != natural:
        h *= 1.7 if width == "single" else 0.62
    return w, h


def build(name: str, res, journal: str = DEFAULT, width: Optional[str] = None, draw: Optional[Callable] = None,
          letters: bool = True):
    """One figure at its printed size, as a matplotlib Figure."""
    from matplotlib.figure import Figure
    spec = SPECS[journal]
    w, h = size_mm(name, spec, width)
    with print_fonts():
        fig = Figure(figsize=(w / MM, h / MM), dpi=150)
        (draw or FIGURES[name].draw)(fig, res)
        to_print(fig, spec, letters)
        _thin_indices(fig)
    return fig


def _thin_indices(fig) -> None:
    """Leave out the indices that would print over others or over a legend."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.ticker import ScalarFormatter
    canvas = FigureCanvasAgg(fig)
    canvas.draw()
    for ax in fig.axes:                       # keep these ticks: a new one could run off the page
        for axis in (ax.xaxis, ax.yaxis):
            if isinstance(axis.get_major_formatter(), ScalarFormatter):        # not the names of the methods
                lo, hi = sorted(axis.get_view_interval())
                axis.set_ticks([v for v in axis.get_majorticklocs() if lo <= v <= hi])
    canvas.draw()
    canvas.draw()                             # the second pass settles the constrained layout
    fig.set_layout_engine("none")             # and it stays there when a label goes
    r = canvas.get_renderer()
    for ax in fig.axes:
        leg = ax.get_legend()
        kept = [leg.get_window_extent(r)] if leg is not None else []
        for t in [t for t in ax.texts if t.get_gid() == "hkl"]:
            box = t.get_window_extent(r)
            if any(min(box.x1, b.x1) > max(box.x0, b.x0) - 1 and min(box.y1, b.y1) > max(box.y0, b.y0) - 1 for b in kept):
                t.remove()
            else:
                kept.append(box)


def _flatten(fig) -> None:
    """Replace see-through fills by the colour they make on white: EPS has no transparency."""
    from matplotlib.colors import to_rgb
    for c in [c for ax in fig.axes for c in ax.collections]:
        a = c.get_alpha()
        if a is not None and a < 1 and len(c.get_facecolor()):
            c.set_alpha(None)
            c.set_facecolor([tuple(a * v + 1 - a for v in to_rgb(f[:3])) for f in c.get_facecolor()])
            c.set_zorder(0.5)

def save(fig, path: str, source: str = "", dpi: int = DPI) -> None:
    """Write a figure from build(), in the format of the path's ending."""
    ext = os.path.splitext(path)[1].lower().lstrip(".")
    kw = {}
    if ext == "png":
        kw = {"metadata": {"Software": f"Longstone {__version__}", "Source": source}}
    elif ext == "pdf":
        kw = {"metadata": {"Creator": f"Longstone {__version__}", "Subject": source}}
    elif ext == "svg":
        kw = {"metadata": {"Creator": f"Longstone {__version__}"}}
    elif ext in ("tif", "tiff"):
        kw = {"pil_kwargs": {"compression": "tiff_lzw"}}
    elif ext == "eps":
        _flatten(fig)
    with print_fonts():
        fig.savefig(path, dpi=dpi, facecolor="white", **kw)


def captions(res, names: Optional[Sequence[str]] = None) -> str:
    """A draft legend for each figure, in plain text."""
    names = names or [k for k, p in FIGURES.items() if p.available(res)]
    head = [f"Draft figure legends from Longstone {__version__} for {res.pattern.name}.",
            "Check each against your figure and your journal's limit. Colours: F. Crameri, Scientific colour maps, "
            "https://doi.org/10.5281/zenodo.1243862; F. Crameri, G. E. Shephard and P. J. Heron, Nat. Commun., 2020, "
            "11, 5444.", ""]
    return "\n".join(head + [f"{k}\n{FIGURES[k].caption(res)}\n" for k in names])


def write_data(name: str, res, path: str) -> None:
    header, rows = FIGURES[name].data(res)

    def cell(v):
        if v is None or (isinstance(v, (float, np.floating)) and not np.isfinite(v)):
            return ""
        return f"{v:.6g}" if isinstance(v, (float, np.floating)) else v
    with open(path, "w", encoding="utf-8", newline="") as f:
        f.write(f"# Longstone {__version__}; source data for the figure '{name}' of {res.pattern.name}\n")
        w = csv.writer(f)
        w.writerow(header)
        w.writerows([cell(v) for v in row] for row in rows)


def write_figures(res, folder: str, base: str, journal: str = DEFAULT, dpi: int = DPI,
                  formats: Sequence[str] = ("png", "pdf")) -> List[str]:
    """Every figure the result has, with its source data, and one file of draft legends."""
    os.makedirs(folder, exist_ok=True)
    names = [k for k, p in FIGURES.items() if p.available(res)]
    paths = []
    for k in names:
        fig = build(k, res, journal)
        for ext in formats:
            p = os.path.join(folder, f"{base}_{k}.{ext}")
            save(fig, p, res.pattern.name, dpi)
            paths.append(p)
        p = os.path.join(folder, f"{base}_{k}_data.csv")
        write_data(k, res, p)
        paths.append(p)
    p = os.path.join(folder, f"{base}_legends.txt")
    with open(p, "w", encoding="utf-8") as f:
        f.write(captions(res, names))
    paths.append(p)
    return paths
