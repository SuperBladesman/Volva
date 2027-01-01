"""
Figures (matplotlib, no GUI dependency). Used by the GUI and the command line.

Colours (4.2): Crameri's Scientific colour maps. Lines and markers on white use the five
white-safe batlowS colours, each at least 3:1 against white and always paired with a second
encoding (marker shape, line style or direct label); text and axes use the oslo ink; a fitted
profile uses vik's dark red. Crameri, F. (2018), Scientific colour maps, Zenodo,
https://doi.org/10.5281/zenodo.1243862; Crameri, Shephard & Heron (2020), Nat. Commun. 11, 5444.
"""

from __future__ import annotations

import numpy as np

from .typeset import mt
from matplotlib.figure import Figure
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from matplotlib.patheffects import withStroke

from .methods import MethodResult

INK = "#0D1925"       # oslo ink
MUTED = "#3B6BAB"     # oslo muted
GRID = "#D1D3D9"      # oslo grid
BLUE = "#011959"      # batlowS 1 (white-safe)
VERM = "#7C1B06"      # vik dark red: fitted profiles, failures
GREEN = "#226061"     # batlowS 4
ORANGE = "#828231"    # batlowS 3
PINK = "#4D734D"      # batlowS 6
NAVY = "#114360"      # batlowS 7
GREY = "#6E7889"      # neutral, 4.4:1 on white


def _style(ax, xlabel=None, ylabel=None, title=None):
    ax.tick_params(colors=INK, labelsize=9)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#8A93A3")
    ax.grid(True, color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    if xlabel:
        ax.set_xlabel(xlabel, color=INK, fontsize=10)
    if ylabel:
        ax.set_ylabel(ylabel, color=INK, fontsize=10)
    if title:
        ax.set_title(title, color=INK, fontsize=11, loc="left")


def _note(ax, text, loc="upper left"):
    x, ha = (0.02, "left") if "left" in loc else (0.98, "right")
    y, va = (0.97, "top") if "upper" in loc else (0.03, "bottom")
    ax.text(x, y, text, transform=ax.transAxes, ha=ha, va=va, fontsize=8, color=INK, gid="note", zorder=6,
            bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#cccccc", alpha=0.9))


HALO = [withStroke(linewidth=2.5, foreground="white")]      # keeps a number legible over a line


def _empty(fig, msg):
    fig.clear()
    ax = fig.add_subplot(111)
    ax.text(0.5, 0.5, msg, ha="center", va="center", color=MUTED, fontsize=12, transform=ax.transAxes)
    ax.set_axis_off()
    return fig


def _tight(fig):
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fig.tight_layout()


# ---------------------------------------------------------------------------
def plot_raw(fig, pattern, background=None, title=None):
    fig.clear()
    ax = fig.add_subplot(111)
    ax.plot(pattern.two_theta, pattern.intensity, color=INK, lw=0.6, label="Data")
    if background is not None and len(background) == len(pattern.two_theta):
        ax.plot(pattern.two_theta, background, color=VERM, lw=1.2, ls="--", label="Background (SNIP)")
        ax.legend(frameon=False, fontsize=8)
    _style(ax, "2θ / °", "Intensity / counts", title or pattern.name)
    _tight(fig)
    return fig


RESID_LIMIT = 5.0      # the residual axis in σ: almost all noise is within ±3σ, misfit shows up to here (#74)


def _normalised(f):
    """(obs − calc) / σ for a fit, with the σ used for its χ²_red; None for a fit made without one."""
    if f.residual is None or f.data_sigma is None or len(f.data_sigma) != len(f.residual):
        return None
    return -np.asarray(f.residual, float) / np.maximum(np.asarray(f.data_sigma, float), 1e-12)


def _residual_panel(axr, pieces, fit_axis=False, hint=""):
    """Residuals in σ on a fixed ±5σ axis with ±3σ lines; points beyond are marked at the edge and counted,
    and fit_axis widens the axis to show them. pieces = [(x, z)]."""
    lim = RESID_LIMIT
    zmax = max((float(np.nanmax(np.abs(z))) for _, z in pieces if len(z)), default=0.0)
    if fit_axis and zmax > lim:
        lim = 1.05 * zmax
    for x, z in pieces:
        axr.plot(x, np.clip(z, -lim, lim), color=MUTED, lw=0.5)
        for sign, mk in ((1, "^"), (-1, "v")):
            out = sign * z > lim
            if out.any():
                axr.plot(x[out], np.full(int(out.sum()), sign * lim * 0.97), ls="", marker=mk, ms=3, color=VERM)
    for k in (-3, 3):
        axr.axhline(k, color=VERM, lw=0.5, ls="--")
    axr.axhline(0, color=INK, lw=0.5)
    axr.set_ylim(-lim, lim)
    if lim == RESID_LIMIT:
        axr.set_yticks([-5, -3, 0, 3, 5])
    n_out = sum(int(np.sum(np.abs(z) > lim)) for _, z in pieces)
    if n_out:
        _note(axr, f"{n_out} point{'s' if n_out != 1 else ''} beyond ±{lim:.0f}σ, largest {zmax:.1f}σ"
                   + (f": {hint}" if hint else ""), loc="upper right")
    _style(axr, "2θ / °", "(obs − calc) / σ")


def fit_owner(res, x):
    """For each 2θ in x, the group_id of the fit that covers it, and whether several do. Fit windows can overlap:
    the fit with the nearest reflection is then the one that describes the point."""
    x = np.asarray(x, float)
    best, owner, count = np.full(len(x), np.inf), np.full(len(x), -1, dtype=object), np.zeros(len(x), int)
    groups = {}
    for f in res.fits:
        if f.residual is not None and len(f.data_x):
            groups.setdefault(f.group_id, []).append(f)
    for gid, fits in groups.items():
        inside = (x >= fits[0].data_x[0] - 1e-9) & (x <= fits[0].data_x[-1] + 1e-9)
        d = np.min([np.abs(x - f.center) for f in fits], axis=0)
        nearer = inside & (d < best)
        best[nearer], owner[nearer] = d[nearer], gid
        count += inside
    return owner, count > 1


def _headroom(ax, rows, pt, share=1.0):
    """The factor by which to raise an axis from zero so that a legend of this many rows clears the data, at the
    figure's present size. share: the part of the axes' slot left after labels and title."""
    h = ax.get_position().height * ax.figure.get_figheight() * share
    return 1 / (1 - min(0.5, (rows * 1.5 + 0.6) * pt / 72 / max(h, 0.5)))


def family_label(fam):
    """Reflection families with their indices in italics: 00l, l = 1, hk0."""
    return {"00l": "00$l$", "hk0": "$hk$0", "hk0, h − k ≠ 3n": "$hk$0, $h$ − $k$ ≠ 3$n$", "l = 1": "$l$ = 1",
            "affected, l even": "affected, $l$ even", "affected, l odd": "affected, $l$ odd"}.get(fam, fam)


def plot_pattern(fig, res, residuals="sigma", fit_axis=False, hint=""):
    """Whole pattern: data, background, fitted groups, peak ticks and residuals.

    residuals="sigma" (the window): (obs − calc) / σ in its own panel, fixed at ±5σ unless fit_axis.
    residuals="difference" (exported figures): the conventional difference curve, obs − calc on the data's
    own scale, offset below the pattern."""
    if res is None:
        return _empty(fig, "No analysis yet")
    fig.clear()
    if residuals == "difference":
        ax = fig.add_subplot(111)
        axr = None
    else:
        gs = GridSpec(2, 1, height_ratios=[4, 1], hspace=0.05, figure=fig)
        ax = fig.add_subplot(gs[0])
        axr = fig.add_subplot(gs[1], sharex=ax)
    tt, I, bg = res.two_theta, res.intensity, res.background
    ax.plot(tt, I, color=INK, lw=0.5, label="Data")
    ax.plot(tt, bg, color=GREY, lw=1.0, ls="--", label=f"Background (SNIP ±{res.bg_half_width:.2f}°)")
    seen = set()
    for f in res.fits:
        if f.fit_x is None or f.group_id in seen:
            continue
        seen.add(f.group_id)
        y = f.fit_total + np.interp(f.fit_x, tt, bg)
        if axr is None:
            y = np.where(fit_owner(res, f.fit_x)[0] == f.group_id, y, np.nan)
        ax.plot(f.fit_x, y, color=VERM, lw=1.2)
    use = {id(p.fit): p for p in res.peaks}
    ytop = I.max()
    for f in res.fits:
        p = use.get(id(f))
        if not f.accepted:
            ax.plot(f.center, ytop * 1.04, marker="x", color=GREY, ms=6, mew=1.2)
        elif p is not None and p.resolution_limited:
            ax.plot(f.center, ytop * 1.04, marker="*", color=ORANGE, ms=8)
        elif p is not None and not p.use:
            ax.plot(f.center, ytop * 1.04, marker="|", color=GREY, ms=5, mew=1.2)
        else:
            ax.plot(f.center, ytop * 1.04, marker="|", color=BLUE, ms=10, mew=1.5)
    st = getattr(res, "stacking", None)
    if st is not None and st.all_lines:
        # calculated reflections of the analysed phase, coloured and shaped by family (4.2)
        for hkl, t, fam, F, phi, ds in st.all_lines:
            col, mk = _FAMILY_STYLE.get(fam, (GREY, "|"))
            ax.plot(t, ytop * 1.13, marker=mk, color=col, ms=5, ls="",
                    mfc="white" if fam == "hk0, h − k ≠ 3n" else col)
    elif getattr(res, "indexing", None) is not None and res.indexing.lines:
        lo, hi = float(tt.min()), float(tt.max())
        for L in res.indexing.lines:
            if lo <= L.two_theta <= hi and L.phase == res.indexing.primary:
                ax.plot(L.two_theta, ytop * 1.13, marker="|", color=MUTED, ms=7, mew=1)
    handles = [Line2D([], [], color=INK, lw=0.8, label="Data"),
               Line2D([], [], color=GREY, lw=1, ls="--", label="Background"),
               Line2D([], [], color=VERM, lw=1.2, label="Fitted profile"),
               Line2D([], [], color=BLUE, marker="|", ls="", ms=10, mew=1.5, label="Peak used"),
               Line2D([], [], color=ORANGE, marker="*", ls="", ms=8, label="Resolution-limited"),
               Line2D([], [], color=GREY, marker="x", ls="", ms=6, label="Fit rejected")]
    if any(f.accepted and id(f) in use and not use[id(f)].use and not use[id(f)].resolution_limited for f in res.fits):
        handles.insert(4, Line2D([], [], color=GREY, marker="|", ls="", ms=5, mew=1.2, label="Peak not used"))
    if st is not None and st.all_lines:
        fams = []
        for _, _, fam, _, _, _ in st.all_lines:
            if fam not in fams:
                fams.append(fam)
        for fam in fams:
            col, mk = _FAMILY_STYLE.get(fam, (GREY, "|"))
            handles.append(Line2D([], [], color=col, marker=mk, ls="", ms=5, label=family_label(fam),
                                  mfc="white" if fam == "hk0, h − k ≠ 3n" else col))
    if axr is None:
        # the difference curve on the data's scale, offset below the lowest point of the pattern
        diffs = [(f.data_x, np.where(fit_owner(res, f.data_x)[0] == f.group_id, -np.asarray(f.residual, float), np.nan))
                 for f in {g.group_id: g for g in res.fits if g.residual is not None}.values()]
        span = max((float(np.nanmax(np.abs(d))) for _, d in diffs if np.isfinite(d).any()), default=0.0)
        off = float(np.min(I)) - 0.05 * ytop - span
        for x, d in diffs:
            ax.plot(x, d + off, color=MUTED, lw=0.5)
        ax.axhline(off, color=INK, lw=0.4)
        handles.append(Line2D([], [], color=MUTED, lw=0.8, label="Difference (obs − calc)"))
    wide = ax.figure.get_figwidth()
    ncol = min(3 if len(handles) <= 7 else 4, max(2, int(wide / 1.65)))
    rows = -(-len(handles) // ncol)
    top = 1.18 if (st is not None and st.all_lines) or getattr(res, "indexing", None) is not None else 1.1
    ax.set_ylim(top=ytop * top * _headroom(ax, rows, 8, 0.85))      # the legend goes above the ticks, never over them
    ax.legend(handles=handles, frameon=False, fontsize=8, ncol=ncol, loc="upper right", columnspacing=1.2,
              borderaxespad=0.2)
    if axr is None:
        _style(ax, "2θ / °", "Intensity / counts", res.pattern.name)
    else:
        _style(ax, None, "Intensity / counts", res.pattern.name)
        ax.tick_params(labelbottom=False)
        # accepted fits only, and each group's residuals once: the peaks of a group share one array
        pieces, seen = [], set()
        for f in res.fits:
            if not f.accepted or f.residual is None or id(f.residual) in seen:
                continue
            seen.add(id(f.residual))
            z = _normalised(f)
            if z is not None:
                pieces.append((np.asarray(f.data_x, float), z))
        _residual_panel(axr, pieces, fit_axis, hint)
    _tight(fig)
    return fig


def plot_peak(fig, res, index, fit_axis=False, hint=""):
    """One peak: data, group fit, Kα1/Kα2 components, residual and numbers."""
    if res is None or not res.peaks:
        return _empty(fig, "No fitted peaks")
    index = max(0, min(index, len(res.peaks) - 1))
    p = res.peaks[index]
    f = p.fit
    fig.clear()
    gs = GridSpec(2, 1, height_ratios=[3, 1], hspace=0.05, figure=fig)
    ax = fig.add_subplot(gs[0])
    axr = fig.add_subplot(gs[1], sharex=ax)
    ax.plot(f.data_x, f.data_y, "o", color=BLUE, ms=3, alpha=0.7, label="Data − background")
    ax.plot(f.fit_x, f.fit_total, color=VERM, lw=1.6, label="Group fit")
    ax.plot(f.fit_x, f.fit_peak_ka1 + f.fit_bg, color=GREEN, lw=1.0, ls="--", label=mt("Kα1"))
    if f.doublet:
        ax.plot(f.fit_x, f.fit_peak - f.fit_peak_ka1 + f.fit_bg, color=ORANGE, lw=1.0, ls=":", label=mt("Kα2"))
    ax.plot(f.fit_x, f.fit_bg, color=GREY, lw=0.8, ls="-.", label="Local background")
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    K, lam = res.settings.K, res.wavelength["ka1"]
    D = K * lam / (p.beta_s * np.cos(p.theta)) if p.beta_s > 0 else np.nan
    lines = [
        f"2θ = {p.two_theta:.3f}°   d = {10 * p.d_nm:.4f} Å" + (f"   hkl {p.hkl}" if p.hkl else ""),
        f"FWHM = {f.fwhm:.4f}° ± {f.fwhm_err:.4f}   η = {f.eta:.2f} ± {f.eta_err:.2f}"
        + (f"   skew {f.skew:+.2f}" if getattr(f, "skew", 0.0) else ""),
        f"Observed  G {p.G_obs:.4f}°  L {p.L_obs:.4f}°",
        f"Instrument G {p.G_inst:.4f}°  L {p.L_inst:.4f}°",
        f"Sample    G {p.G_s:.4f}°  L {p.L_s:.4f}°",
        f"β_obs/β_inst = {p.ratio:.2f}   group R² = {f.r2:.4f}",
    ]
    if p.resolution_limited:
        lines.append("RESOLUTION-LIMITED: size not measurable")
    elif np.isfinite(D):
        lines.append(f"Scherrer {res.settings.size_label} = {D:.1f} nm")
    if f.flags:
        lines.append("flags: " + ", ".join(f.flags))
    _note(ax, "\n".join(mt(x) for x in lines))
    _style(ax, None, "Intensity / counts", f"Peak {index + 1} of {len(res.peaks)}")
    ax.tick_params(labelbottom=False)
    z = _normalised(f)
    if z is not None:
        _residual_panel(axr, [(np.asarray(f.data_x, float), z)], fit_axis, hint)
    else:
        axr.plot(f.data_x, -np.asarray(f.residual, float), color=MUTED, lw=0.8)
        axr.axhline(0, color=INK, lw=0.5)
        _style(axr, "2θ / °", "obs − calc")
    _tight(fig)
    return fig


def plot_gallery(fig, res):
    if res is None or not res.peaks:
        return _empty(fig, "No fitted peaks")
    fig.clear()
    n = len(res.peaks)
    nc = int(np.ceil(np.sqrt(n * 1.5)))
    nr = int(np.ceil(n / nc))
    for i, p in enumerate(res.peaks):
        ax = fig.add_subplot(nr, nc, i + 1)
        f = p.fit
        ax.plot(f.data_x, f.data_y, ".", color=BLUE, ms=2)
        ax.plot(f.fit_x, f.fit_total, color=VERM, lw=1)
        tag = " RL" if p.resolution_limited else ""
        tag += " ×" if not p.use else ""
        ax.set_title(mt(f"{p.two_theta:.2f}°{tag}  R² {f.r2:.3f}"), fontsize=7, color=INK)
        ax.tick_params(labelsize=6)
        ax.set_yticks([])
        for s in ("top", "right", "left"):
            ax.spines[s].set_visible(False)
    _tight(fig)
    return fig


def near_limit(res):
    """Which reflections are at or near the resolution limit."""
    return np.array([bool(p.resolution_limited or "near_resolution_limit" in p.flags) for p in res.peaks], bool)


def size_bounds(res):
    """2θ and lower bound of each reflection too narrow to measure."""
    sch = res.methods.get("scherrer")
    rows = [r for r in (sch.per_peak if sch else []) if r.get("size") is None and r.get("size_bound")]
    return [r["two_theta"] for r in rows], [r["size_bound"] for r in rows]


def headline_line(res):
    """The size that the comparison marks, and what it is; (None, "") when no one size describes the sample."""
    it = res.interpretation
    if it is None or it.headline_size is None or not np.isfinite(it.headline_size) or it.headline.startswith("Anisotropic"):
        return None, ""
    if it.headline_method == "resolution bound":
        return it.headline_size, "the lower bound on the size"
    return it.headline_size, ("the size along the c axis from the fit to the reflection families"
                              if it.headline_method == "family fit" else "the size reported")


def plot_instrument(fig, profile, res=None):
    """
    Instrument profile: total FWHM (Caglioti) with the derived G and L components, the
    Lorentzian fraction η and peak asymmetry, and (after an analysis) sample / instrument breadth.
    """
    from .profiles import compose
    if profile is None:
        return _empty(fig, "No instrument profile loaded")
    fig.clear()
    ncol = 3 if (res is not None and res.peaks) else 2
    gs = GridSpec(1, ncol, width_ratios=[3, 2, 2][:ncol], wspace=0.32, figure=fig)
    lo, hi = profile.two_theta_range
    x = np.linspace(max(5, lo - 10), min(165, hi + 10), 300)
    pk = profile.peaks

    def arr(key, pts):
        return np.array([q.get(key, np.nan) for q in pts], float)

    def fwhm_eta(pts):
        if pts and "fwhm" in pts[0]:
            return arr("fwhm", pts), arr("eta", pts)
        if not pts:
            return np.array([]), np.array([])
        F, E = compose(arr("G", pts), arr("L", pts))
        return np.atleast_1d(F), np.atleast_1d(E)

    used = [q for q in pk if q.get("used", True)]
    out = [q for q in pk if not q.get("used", True)]
    Fu, Eu = fwhm_eta(used)
    Fo, Eo = fwhm_eta(out)

    # --- widths ----------------------------------------------------------------
    ax = fig.add_subplot(gs[0])
    ax.axvspan(lo, hi, color="#f3f3f3", zorder=0, label="Calibrated range")
    total = (profile.fwhm_at(x) if profile.profile_model == "total"
             else np.atleast_1d(compose(profile.G_at(x), profile.L_at(x))[0]))
    ax.plot(x, total, color=INK, lw=1.8, label="Total FWHM (model)")
    ax.plot(x, profile.G_at(x), color=BLUE, lw=1.3, ls="-.", label="Gaussian part G")
    ax.plot(x, profile.L_at(x), color=ORANGE, lw=1.3, ls="--", label="Lorentzian part L")
    ax.plot(arr("two_theta", used), Fu, "o", color=INK, ms=5, mfc="white", label="Standard peaks")
    if out:
        ax.plot(arr("two_theta", out), Fo, "x", color=GREY, ms=6, label="Excluded")
    if res is not None and res.peaks:
        Fs = np.array([compose(p.G_obs, p.L_obs)[0] for p in res.peaks], float).ravel()
        ax.plot([p.two_theta for p in res.peaks], Fs, "^", color=GREEN, ms=5, label="Sample FWHM")
    h, _ = ax.get_legend_handles_labels()
    cols = 2 if ax.get_position().width * ax.figure.get_figwidth() > 2.0 else 1
    ax.set_ylim(0, ax.get_ylim()[1] * _headroom(ax, -(-len(h) // cols), 7, 0.9))      # room for the legend
    ax.legend(frameon=False, fontsize=7, ncol=cols, loc="upper left", columnspacing=1.0, handlelength=1.6)
    _style(ax, "2θ / °", "FWHM / °", "Instrument width")

    # --- shape ------------------------------------------------------------------
    ax2 = fig.add_subplot(gs[1])
    ax2.axvspan(lo, hi, color="#f3f3f3", zorder=0)
    ee = arr("eta_err", used) if used and "eta_err" in used[0] else None
    ax2.errorbar(arr("two_theta", used), Eu, yerr=ee, fmt="o", color=BLUE, ms=5, capsize=2, lw=1,
                 label="η (standard)")
    Ex = (profile.eta_at(x) if profile.profile_model == "total"
          else np.atleast_1d(compose(profile.G_at(x), profile.L_at(x))[1]))
    ax2.plot(x, Ex, color=BLUE, lw=1.5, label="η (model)")
    if used and "skew" in used[0]:
        ax2.plot(arr("two_theta", used), arr("skew", used), "s", color=ORANGE, ms=5, mec=INK, mew=0.4,
                 label="Asymmetry (skew)")
    ax2.axhline(0, color=INK, lw=0.5)
    ax2.set_ylim(-0.1, 1.1)
    ax2.legend(frameon=False, fontsize=7, loc="upper left")
    _style(ax2, "2θ / °", "η and skew", "Peak shape")

    # --- sample / instrument ------------------------------------------------------
    if ncol == 3:
        ax3 = fig.add_subplot(gs[2])
        thr = res.settings.resolution_ratio
        xs = np.array([p.two_theta for p in res.peaks], float)
        ys = np.array([p.ratio for p in res.peaks], float)
        near = near_limit(res)
        ax3.plot(xs[~near], ys[~near], "o", color=BLUE, ms=5.5)
        if near.any():
            ax3.plot(xs[near], ys[near], "^", color=ORANGE, ms=6.5)
        ax3.axhline(thr, color=VERM, ls="--", lw=1)
        ax3.text(0.98, thr, f" limit {thr:g}", transform=ax3.get_yaxis_transform(), ha="right", va="bottom",
                 fontsize=8, color=VERM)
        ax3.set_ylim(bottom=0.8)
        _style(ax3, "2θ / °", mt("β_obs / β_inst"), "Sample / instrument")
    _tight(fig)
    return fig


def plot_sizes(fig, res):
    """Per-reflection sizes (Scherrer, single-line) and single-line strains vs 2θ."""
    if res is None or not res.methods:
        return _empty(fig, "No results")
    sch = res.methods.get("scherrer")
    sl = res.methods.get("single_line")
    fig.clear()
    strain = bool(sl and sl.plot.get("xs"))
    gs = GridSpec(2, 1, height_ratios=[3, 2], hspace=0.22, figure=fig)
    ax = fig.add_subplot(gs[0] if strain else gs[:])
    lab = res.settings.size_label
    if sch and sch.plot:
        ax.errorbar(sch.plot["x"], sch.plot["y"], yerr=sch.plot["yerr"], fmt="o", color=BLUE, ms=6,
                    capsize=2, lw=1, label="Scherrer (all breadth = size)")
        if sch.size_nm:
            ax.axhline(sch.size_nm, color=BLUE, lw=0.8, ls=":")
    xb, yb = size_bounds(res)
    if xb:
        ax.plot(xb, yb, "^", color=NAVY, ms=8, label="Resolution-limited (lower bound)")
    if sl and sl.plot.get("x"):
        ax.errorbar(np.array(sl.plot["x"]) + 0.3, sl.plot["y"], yerr=sl.plot["yerr"], fmt="s", color=ORANGE,
                    ms=5, mfc="white", capsize=2, lw=1, label="Single-line (Lorentzian part)")
    for p in res.peaks:
        if p.hkl and p.use:
            ax.annotate(p.hkl, (p.two_theta, 0), xycoords=("data", "axes fraction"), xytext=(0, 3), rotation=90,
                        va="bottom", textcoords="offset points", ha="center", fontsize=7, color=MUTED, path_effects=HALO,
                        gid="hkl")
    h, _ = ax.get_legend_handles_labels()
    if h:
        ax.set_ylim(0, ax.get_ylim()[1] * _headroom(ax, len(h), 8, 0.9))
        ax.legend(frameon=False, fontsize=8, loc="upper right")
    _style(ax, None, mt(f"{lab} / nm"), "Size by reflection")
    if not strain:
        ax.set_xlabel("2θ / °")
        _tight(fig)
        return fig
    ax.tick_params(labelbottom=False)
    ax2 = fig.add_subplot(gs[1], sharex=ax)
    if strain:
        ax2.errorbar(sl.plot["xs"], sl.plot["ys"], yerr=sl.plot["yserr"], fmt="D", color=GREEN, ms=5,
                     capsize=2, lw=1, label="Single-line strain (Gaussian part)")
        ax2.axhline(0, color=INK, lw=0.5)
    _style(ax2, "2θ / °", "Strain $e$ / %", "Strain by reflection (single-line, Gaussian part)")
    _tight(fig)
    return fig


# the linear plots' axis labels in mathtext where the plain form has nested superscripts
_LABELS = {"(β*/d*²) / nm": r"$\beta^*/d^{*2}$ / $10^{-3}$ nm",
           "(β*/d*)² / 10⁻³": r"$(\beta^*/d^*)^2$ / $10^{-3}$"}


def _axis_label(text):
    return _LABELS.get(text, mt(text))


_LIN_TITLES = {"monshi": "Monshi–Scherrer", "wh": "Williamson–Hall (UDM)",
               "voigt_wh": "Voigt Williamson–Hall", "hw": "Halder–Wagner"}


def _band(ax, x, y, m, b, color):
    """Line with 95% confidence band from OLS."""
    from scipy import stats
    x = np.asarray(x)
    y = np.asarray(y)
    n = len(x)
    xs = np.linspace(min(0, x.min()), x.max() * 1.05, 200)
    ys = m * xs + b
    ax.plot(xs, ys, color=color, lw=1.4)
    if n > 2:
        res = y - (m * x + b)
        s = np.sqrt(np.sum(res**2) / (n - 2))
        sxx = np.sum((x - x.mean()) ** 2)
        t = stats.t.ppf(0.975, n - 2)
        se = s * np.sqrt(1 / n + (xs - x.mean()) ** 2 / sxx)
        ax.fill_between(xs, ys - t * se, ys + t * se, color=color, alpha=0.12, lw=0)


def plot_linear(fig, res, key):
    if res is None or key not in res.methods:
        return _empty(fig, "No results")
    r: MethodResult = res.methods[key]
    if not r.success or not r.plot:
        return _empty(fig, f"{_LIN_TITLES.get(key, key)}: {r.message or 'not available'}")
    fig.clear()
    ax = fig.add_subplot(111)
    x = np.array(r.plot["x"])
    y = np.array(r.plot["y"])
    sc = r.plot.get("scale", 1.0)
    if key == "voigt_wh":
        y2 = np.array(r.plot["y2"])
        ax.errorbar(x, y, yerr=r.plot["yerr"], fmt="o", color=BLUE, ms=6, capsize=2, label=mt("Lorentzian β_L cos θ (size)"))
        ax.errorbar(x, y2, yerr=r.plot["y2err"], fmt="s", color=ORANGE, ms=6, mfc="white", capsize=2,
                    label=mt("Gaussian β_G cos θ (strain)"))
        mL, bL = r.plot["fit1"]
        _band(ax, x, y, mL * sc, bL * sc, BLUE)
        xs = np.linspace(0, x.max() * 1.05, 50)
        ax.plot(xs, r.plot["fit2"][0] * sc * xs, color=ORANGE, lw=1.4, ls="--")
        ax.set_ylim(top=ax.get_ylim()[1] + 0.22 * np.ptp(ax.get_ylim()))      # room for the results
        ax.legend(frameon=False, fontsize=8, loc="lower right")
    else:
        kx = 1e3 if key == "hw" else 1.0
        x = kx * x
        ax.errorbar(x, y, yerr=r.plot.get("yerr"), fmt="o", color=BLUE, ms=6, capsize=2)
        _band(ax, x, y, r.slope * sc / kx, r.intercept * sc, VERM)
        for p_x, p_y, p in zip(x, y, [q for q in res.peaks if q.use and not q.resolution_limited and q.beta_s > 0]):
            if p.hkl:
                ax.annotate(p.hkl, (p_x, p_y), xytext=(4, 4), textcoords="offset points", fontsize=7, color=MUTED,
                            gid="hkl")
    lines = [f"n = {r.n}"]
    if r.r2 is not None and np.isfinite(r.r2) and key != "voigt_wh":
        lines.append(f"R² = {r.r2:.3f}")
    lines.append(f"Size: {r.size_text()}")
    if key != "monshi":
        lines.append(f"Strain: {r.strain_text()}")
    else:
        lines.append(f"Slope = {r.slope:.3f} ± {r.slope_err:.3f} (1 for pure size)")
    for w in r.warnings[:2]:
        lines.append("⚠ " + w[:70] + ("…" if len(w) > 70 else ""))
    _note(ax, "\n".join(mt(x) for x in lines))
    _style(ax, _axis_label(r.plot["xlabel"]), _axis_label(r.plot["ylabel"]), _LIN_TITLES.get(key, r.name))
    _tight(fig)
    return fig


def plot_comparison(fig, res):
    """Dot-and-whisker comparison of size and strain across methods."""
    if res is None or not res.methods:
        return _empty(fig, "No results")
    order = ["scherrer", "single_line", "monshi", "wh", "voigt_wh", "hw"]
    rs = [res.methods[k] for k in order if k in res.methods]
    fig.clear()
    strain = any(r.strain is not None or r.strain_upper is not None for r in rs)
    gs = GridSpec(1, 2, wspace=0.08, figure=fig)
    ax = fig.add_subplot(gs[0] if strain else gs[:])
    ypos = np.arange(len(rs))[::-1]
    head, _ = headline_line(res)
    for yv, r in zip(ypos, rs):
        if r.size_nm is not None and np.isfinite(r.size_nm):
            ax.errorbar(r.size_nm, yv, xerr=r.size_err if r.size_err else None, fmt="o", color=BLUE, ms=7,
                        capsize=3, lw=1.2)
            ax.annotate(f"{r.size_nm:.1f}", (r.size_nm, yv), xytext=(0, 7), textcoords="offset points",
                        ha="center", fontsize=8, color=INK,
                        path_effects=HALO)
        elif r.size_bound_nm:
            ax.plot(r.size_bound_nm, yv, marker=">", color=ORANGE, ms=8, mec=INK, mew=0.4)
            ax.annotate(f"> {r.size_bound_nm:.0f}", (r.size_bound_nm, yv), xytext=(0, 7),
                        textcoords="offset points", ha="center", fontsize=8, color=INK)
        else:
            ax.annotate("not available", (0.02, yv), xycoords=("axes fraction", "data"), fontsize=8, color=MUTED,
                        va="center")
    if head is not None:
        ax.axvline(head, color=VERM, lw=0.8, ls="--")
    short = {"scherrer": "Scherrer", "single_line": "Single-line Voigt", "monshi": "Monshi",
             "wh": "W–H (UDM)", "voigt_wh": "Voigt W–H", "hw": "Halder–Wagner"}
    ax.set_yticks(ypos)
    ax.set_yticklabels([short.get(r.key, r.name) for r in rs], fontsize=9)
    it = res.interpretation
    if it is not None and it.strain_state == "resolved":
        for yv, r in zip(ypos, rs):
            if r.key == "scherrer" and r.size_nm:
                ax.annotate("lower bound (strain present)", (r.size_nm, yv), xytext=(0, -12),
                            textcoords="offset points", ha="center", fontsize=7, color=MUTED, path_effects=HALO,
                            gid="note")
    ax.set_xlim(left=0)
    ax.set_ylim(-0.6, len(rs) - 0.3)
    _style(ax, mt(f"{res.settings.size_label} / nm"), None, "Size")
    if not strain:
        fig.subplots_adjust(left=0.17, right=0.97, bottom=0.12, top=0.9)
        return fig
    ax2 = fig.add_subplot(gs[1], sharey=ax)
    for yv, r in zip(ypos, rs):
        if r.strain_significant is False and r.strain_upper is not None:
            ax2.plot([0, 100 * r.strain_upper], [yv, yv], color=GREY, lw=3, solid_capstyle="round")
            none = r.strain_upper <= 1e-7
            ax2.annotate("none detected" if none else f"< {100 * r.strain_upper:.3f}", (100 * r.strain_upper, yv), xytext=(4, 0),
                         textcoords="offset points", va="center", fontsize=8, color=MUTED)
        elif r.strain is not None and np.isfinite(r.strain):
            ax2.errorbar(100 * r.strain, yv, xerr=100 * r.strain_err if r.strain_err else None, fmt="s",
                         color=GREEN, ms=7, capsize=3, lw=1.2)
            ax2.annotate(f"{100 * r.strain:.3f}", (100 * r.strain, yv), xytext=(0, 7), textcoords="offset points",
                         ha="center", fontsize=8, color=INK,
                        path_effects=HALO)
    ax2.axvline(0, color=INK, lw=0.5)
    ax2.tick_params(labelleft=False)
    _style(ax2, "Strain $e$ / %", None, "Strain (grey bar = upper limit)")
    fig.subplots_adjust(left=0.17, right=0.97, bottom=0.12, top=0.9, wspace=0.08)
    return fig


_FAMILY_STYLE = {"00l": (BLUE, "o"), "hk0": (ORANGE, "s"), "hk0, h − k ≠ 3n": (ORANGE, "<"), "control": (GREEN, "D"),
                 "affected": (PINK, "^"), "affected, l even": (PINK, "^"), "affected, l odd": (NAVY, "v"),
                 "l = 1": (GREY, "+")}


def plot_faults(fig, res, single=False):
    """The fault plot (excess Lorentzian breadth against F = |l|/(c d*)) and breadths against phi (4.2).
    single: the fault plot alone (the results dashboard)."""
    st = getattr(res, "stacking", None) if res is not None else None
    if st is None or not st.lines:
        return _empty(fig, "No stacking model for this phase")
    fig.clear()
    if single:
        ax = fig.add_subplot(1, 1, 1)
        ax2 = Figure().add_subplot(1, 1, 1)      # drawn on, never shown
    else:
        ax = fig.add_subplot(1, 2, 1)
        ax2 = fig.add_subplot(1, 2, 2)
    seen = set()
    for r in st.lines:
        col, mk = _FAMILY_STYLE.get(r.family, (GREY, "o"))
        lab = family_label(r.family)
        lab = None if lab in seen else lab
        seen.add(family_label(r.family))
        mfc = col if r.in_fit else "white"
        ex = r.excess - getattr(r, "cross", 0.0)          # less the cross-strain term, when it is in the model
        if np.isfinite(ex):
            ax.errorbar(r.F, 1000 * ex, yerr=1000 * r.excess_err, fmt=mk, color=col, mfc=mfc, ms=6,
                        capsize=2, lw=1, label=lab, zorder=4)
            ax.annotate(r.label, (r.F, 1000 * ex), xytext=(3, 3), textcoords="offset points", fontsize=7,
                        color=MUTED, path_effects=HALO, gid="hkl")
        ax2.errorbar(r.phi_deg, 1000 * r.beta_L, yerr=1000 * r.beta_L_err, fmt=mk, color=col, mfc=mfc, ms=6,
                     capsize=2, lw=1, label=lab)
    if st.fit_ok:
        x = np.linspace(0, 1, 50)
        for k, b in st.B_rod.items():
            col = _FAMILY_STYLE.get(k, (VERM, "^"))[0]
            ax.plot(x, 1000 * b * x, color=col, lw=1)
            ax.fill_between(x, 1000 * (b - st.B_rod_err[k]) * x, 1000 * (b + st.B_rod_err[k]) * x, color=col,
                            alpha=0.15, lw=0)
        ph = np.linspace(0, 90, 181)
        ax2.plot(ph, 1000 * st.size_term(ph), color=INK, lw=1,
                 label=f"size term ({st.shape})" + (" + strain at each line" if st.strain_in_fit else ""))
        if st.strain_in_fit:
            fit = [r for r in st.lines if r.in_fit and np.isfinite(r.model_size)]
            ax2.plot([r.phi_deg for r in fit], [1000 * r.model_size for r in fit], "x", color=INK, ms=5,
                     label="fault-free model at each line")
    ax.axhline(0, color=INK, lw=0.5)
    ax.set_xlim(0, 1.02)
    _style(ax, r"$F = |l|\,/\,(c\,d^*)$", mt("Excess Lorentzian breadth / 10⁻³ nm⁻¹"), "Fault plot")
    _note(ax, "Faulting puts the affected lines on a line through the origin;\nopen symbols are not in the fit"
          + ("; the cross-strain\nterm s X is taken off each excess" if getattr(st, "cross_in_fit", False) else ""),
          loc="upper left")
    ax.legend(frameon=False, fontsize=7, loc="center left", bbox_to_anchor=(1.07, 0.5))   # clear of the 00l lines at F = 1
    ax2.set_ylim(bottom=0)
    _style(ax2, r"φ, angle between $d^*$ and $c^*$ / °", (r"$\beta^*$" if st.breadth.startswith("total") else r"$\beta^*_\mathrm{L}$") + r" / $10^{-3}$ nm$^{-1}$", f"{st.phase}: {st.model} stacking")
    h, l = ax2.get_legend_handles_labels()
    keep = [(a, b) for a, b in zip(h, l) if b not in seen]        # the families are keyed beside the fault plot
    if keep:
        ax2.legend(*zip(*keep), frameon=False, fontsize=7)
    _tight(fig)
    return fig
