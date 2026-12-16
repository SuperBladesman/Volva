"""
Numbers and figures for the Völva guide (#77), computed from the bundled examples, so that no number in the
guide is typed by hand. Run through `python tools/build_guide.py --values`.

Every value is stored as the text the guide prints, rounded as it is printed; tests/test_guide.py recomputes
them and compares.
"""

from __future__ import annotations

import json
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
EX = os.path.join(ROOT, "examples")
P3_SPEC = {"cell": [2.89, 2.89, 16.8, 90, 90, 120], "space_group": "R -3 m", "name": "P3"}
P3_FILE = "SYNTHETIC_P3_faulted.xy"
FIG_W, FIG_H, FIG_DPI = 5.4, 3.3, 200       # drawn at twice the size shown: about 540 px wide in the Help pane


def _pm(v, e, nd=1):
    if e is None or not np.isfinite(e):
        return f"{v:.{nd}f}"
    return f"{v:.{nd}f} ± {e:.{nd}f}"


def _sci(x, nd=3):
    """4.366 × 10<sup>−3</sup>: a power of ten as the guide prints it."""
    m, e = f"{x:.{nd}e}".split("e")
    return f"{m.replace('-', '−')} × 10<sup>{int(e):d}</sup>".replace("<sup>-", "<sup>−")


def _pct(v, e=None, nd=3):
    return _pm(100 * v, None if e is None else 100 * e, nd)


def analyses():
    """Run the worked examples. Returns (profile, size-and-strain result, size-only result, P3 result)."""
    from volva.instrument import InstrumentProfile
    from volva.io import load_pattern
    from volva.pipeline import AnalysisSettings, run_analysis
    prof = InstrumentProfile.load(os.path.join(EX, "SYNTHETIC_LaB6_profile.json"))
    strain = run_analysis(load_pattern(os.path.join(EX, "SYNTHETIC_CeO2_Lvol34nm_strain0.106pc.xy")), prof,
                          AnalysisSettings())
    size = run_analysis(load_pattern(os.path.join(EX, "SYNTHETIC_CeO2_Lvol34nm.xy")), prof, AnalysisSettings())
    p3 = run_analysis(load_pattern(os.path.join(EX, P3_FILE)), prof,
                      AnalysisSettings(phases=[dict(P3_SPEC)], stacking="auto"))
    return prof, strain, size, p3


def compute_values(prof, strain, size, p3) -> dict:
    from volva import constants as C
    from volva.profiles import voigt_integral_breadth
    v = {}
    lam = strain.wavelength["ka1"]
    # thresholds quoted in the guide, read from constants.py so that a change there shows here
    for name in ("SIGNIFICANCE_SIGMA", "DEFAULT_PROMINENCE_SIGMA", "MIN_AREA_SIGNIFICANCE_ACCEPT", "GUIDED_AREA_SIGMA",
                 "MIN_FWHM_FRACTION_OF_INSTRUMENT", "DEFAULT_RESOLUTION_RATIO", "DEFAULT_MIN_R2", "MAX_CHI2_RED_WEAK",
                 "DEFAULT_MC_SAMPLES", "MIN_PEAKS_LINEAR", "BG_WIDTH_FACTOR", "BG_MIN_HALF_WIDTH", "BG_MAX_HALF_WIDTH",
                 "INST_REL_UNC_FLOOR", "MATERIAL_STRAIN_FRACTION", "ANISOTROPY_CV_PCT", "ANISOTROPY_P",
                 "FAULT_SIGNIFICANCE", "FAULT_MAX", "FAULT_FIRST_ORDER_MAX", "PROJECTION_TEST_P", "CONTROL_AGREEMENT",
                 "FAMILY_STRAIN_P", "SHAPE_DELTA_AIC", "LINE_SIGMA_FLOOR", "MIN_FAULT_UNAFFECTED",
                 "MIN_FAULT_AFFECTED", "GUIDED_CENTRE_FWHM", "MIN_DISPLACEMENT_LINES", "BG_HALF_WIDTH_WARN",
                 "FAULT_DETECTION_DB_ABC", "GUIDED_MIN_INTENSITY"):
        val = getattr(C, name)
        v[f"c.{name}"] = f"{val:g}"
    v["c.INST_REL_UNC_FLOOR_PCT"] = f"{100 * C.INST_REL_UNC_FLOOR:g}"
    v["c.MATERIAL_STRAIN_FRACTION_PCT"] = f"{100 * C.MATERIAL_STRAIN_FRACTION:g}"
    v["c.LINE_SIGMA_FLOOR_PCT"] = f"{100 * C.LINE_SIGMA_FLOOR:g}"
    v["c.FAULT_FLOOR_TWIN"] = f"{2 * C.FAULT_DETECTION_DB_ABC:g}"      # the twin probability at the ABC floor
    v["cu.ka1"] = f"{C.WAVELENGTHS['Cu Ka']['ka1']:.7f}"
    v["cu.ka2"] = f"{C.WAVELENGTHS['Cu Ka']['ka2']:.7f}"
    v["cu.ratio"] = f"{C.WAVELENGTHS['Cu Ka']['ratio']:g}"

    # ---- the instrument profile
    v["inst.U"], v["inst.V"], v["inst.W"] = (_sci(x) for x in (prof.FU, prof.FV, prof.FW))
    v["inst.npeaks"] = str(len(prof.peaks))
    v["inst.range"] = f"{prof.two_theta_range[0]:.0f}–{prof.two_theta_range[1]:.0f}"
    v["inst.lo"], v["inst.hi"] = f"{prof.two_theta_range[0]:.0f}", f"{prof.two_theta_range[1]:.0f}"
    c = prof.eta_coef or [0.5]
    v["inst.eta"] = f"{c[0]:.2f}" if len(c) == 1 else f"{c[0]:.3f} + {c[1]:.2e} × 2θ"

    # ---- one reflection taken through the correction: the strongest-angle line near 56°
    p = min(strain.peaks, key=lambda q: abs(q.two_theta - 56.3))
    th = p.theta
    v["pk.tt"] = f"{p.two_theta:.2f}"
    v["pk.hkl"] = "311"
    v["pk.fwhm"] = f"{p.fit.fwhm:.4f}"
    v["pk.eta"] = f"{p.fit.eta:.2f}"
    v["pk.Gobs"], v["pk.Lobs"] = f"{p.G_obs:.4f}", f"{p.L_obs:.4f}"
    v["pk.Ginst"], v["pk.Linst"] = f"{p.G_inst:.4f}", f"{p.L_inst:.4f}"
    v["pk.Gs"], v["pk.Ls"] = f"{p.G_s:.4f}", f"{p.L_s:.4f}"
    v["pk.bobs"], v["pk.binst"] = f"{p.beta_obs_deg:.4f}", f"{p.beta_inst_deg:.4f}"
    bs_deg = np.degrees(p.beta_s)
    v["pk.bs"] = f"{bs_deg:.4f}"
    v["pk.ratio"] = f"{p.ratio:.2f}"
    size_of = lambda b_deg: lam / (np.radians(b_deg) * np.cos(th))          # K = 1, integral breadth
    v["pk.L_voigt"] = f"{size_of(bs_deg):.1f}"
    # the two shortcuts on total integral breadths
    b_q = np.sqrt(max(p.beta_obs_deg ** 2 - p.beta_inst_deg ** 2, 0.0))
    b_l = p.beta_obs_deg - p.beta_inst_deg
    v["pk.bs_quad"], v["pk.bs_lin"] = f"{b_q:.4f}", f"{b_l:.4f}"
    v["pk.L_quad"], v["pk.L_lin"] = f"{size_of(b_q):.1f}", f"{size_of(b_l):.1f}"
    v["pk.quad_pct"] = f"{100 * (size_of(b_q) / size_of(bs_deg) - 1):+.0f}".replace("-", "−")
    v["pk.lin_pct"] = f"{100 * (size_of(b_l) / size_of(bs_deg) - 1):+.0f}".replace("-", "−")
    v["pk.bGs"], v["pk.bLs"] = f"{np.degrees(p.beta_Gs):.4f}", f"{np.degrees(p.beta_Ls):.4f}"
    v["pk.check_bs"] = f"{float(voigt_integral_breadth(p.G_s, p.L_s)):.4f}"
    v["pk.bs_err"] = f"{np.degrees(p.beta_s_err):.4f}"
    v["pk.Lmax"] = f"{lam / (p.beta_min * np.cos(th)):.0f}"          # the size at the resolution threshold

    # ---- the six methods on the size-and-strain example
    m = strain.methods
    names = {"scherrer": "Scherrer", "single_line": "Single-line Voigt", "monshi": "Monshi",
             "wh": "Williamson–Hall", "voigt_wh": "Voigt Williamson–Hall", "hw": "Halder–Wagner"}
    for key in names:
        r = m[key]
        v[f"ss.{key}.size"] = r.size_text().replace(" nm", "").replace("—", "–")
        v[f"ss.{key}.strain"] = r.strain_text().replace("—", "–")
    v["ss.n"] = str(sum(1 for q in strain.peaks if q.use))
    v["ss.wh.slope"] = _sci(m['wh'].slope, 2)
    v["ss.wh.intercept"] = _sci(m['wh'].intercept, 2)
    v["ss.hw.slope"] = f"{m['hw'].slope:.4f}"
    v["ss.hw.intercept"] = _sci(m['hw'].intercept, 2)
    v["ss.monshi.slope"] = _pm(m["monshi"].slope, m["monshi"].slope_err, 2)
    it = strain.interpretation
    v["ss.verdict"] = it.verdict
    v["ss.headline"] = it.headline
    sc = [q for q in m["scherrer"].per_peak if q.get("size")]
    v["ss.scherrer.first"] = f"{sc[0]['size']:.1f}"
    v["ss.scherrer.last"] = f"{sc[-1]['size']:.1f}"
    v["ss.scherrer.first_tt"] = f"{sc[0]['two_theta']:.1f}"
    v["ss.scherrer.last_tt"] = f"{sc[-1]['two_theta']:.1f}"

    # ---- the size-only example
    ms = size.methods
    v["so.verdict"] = size.interpretation.verdict
    v["so.headline"] = size.interpretation.headline
    v["so.monshi.slope"] = _pm(ms["monshi"].slope, ms["monshi"].slope_err, 2)
    v["so.wh.strain"] = ms["wh"].strain_text()
    v["so.scherrer.size"] = ms["scherrer"].size_text().replace(" nm", "")

    # ---- the layered example
    st, fr = p3.stacking, p3.stacking.faults
    v["p3.verdict"] = fr.verdict
    v["p3.headline"] = p3.interpretation.headline
    v["p3.Lc"] = _pm(st.L_c, st.L_c_err)
    v["p3.Lab"] = _pm(st.L_ab, st.L_ab_err)
    v["p3.Brod"] = _pm(fr.B_rod, fr.B_rod_err, 4)
    v["p3.Lambda"] = _pm(fr.Lambda_c, fr.Lambda_c_err)
    for pr in fr.probabilities:
        v[f"p3.p.{pr.model}"] = _pm(pr.value, pr.err, 4)
    v["p3.d"] = f"{st.layer_nm:.3f}"
    v["p3.dB"] = f"{st.layer_nm * fr.B_rod:.4f}"
    v["p3.control"] = str(fr.control.get("status"))
    fams = {}
    for line in st.lines:
        fams.setdefault(line.family, []).append(line.label)
    for k, labels in fams.items():
        v[f"p3.fam.{k}"] = ", ".join(labels)
    v["p3.n_affected"] = str(fr.n_affected)
    v["p3.n_unaffected"] = str(fr.n_unaffected)
    return v


# -------------------------------------------------------------------------------------------------------------
# figures
# -------------------------------------------------------------------------------------------------------------
def _style():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({
        "font.size": 10, "axes.labelsize": 10, "axes.titlesize": 10, "legend.fontsize": 9, "xtick.labelsize": 8,
        "ytick.labelsize": 8, "axes.spines.top": False, "axes.spines.right": False, "xtick.direction": "out",
        "ytick.direction": "out", "legend.frameon": False, "axes.titlelocation": "left",
        "axes.titleweight": "normal", "savefig.dpi": FIG_DPI, "savefig.bbox": "tight", "mathtext.fontset": "dejavusans",
    })
    return plt


def _save(fig, out, name):
    os.makedirs(out, exist_ok=True)
    fig.savefig(os.path.join(out, name), dpi=FIG_DPI, bbox_inches="tight", facecolor="white",
                metadata={"Software": None})
    import matplotlib.pyplot as plt
    plt.close(fig)


def explanatory_figures(out):
    """Figures that explain an idea; they need no data."""
    plt = _style()
    from volva.plots import BLUE, GREEN, ORANGE, INK, GREY, VERM
    from volva.profiles import pv_integral_breadth

    # 1. peak shapes of one FWHM, and the integral breadth of the Lorentzian as a rectangle
    x = np.linspace(-4, 4, 2001)
    w = 1.0
    g = np.exp(-4 * np.log(2) * x**2 / w**2)
    lo = 1 / (1 + 4 * x**2 / w**2)
    pv = 0.5 * g + 0.5 * lo
    fig, ax = plt.subplots(figsize=(FIG_W, FIG_H))
    ax.plot(x, g, color=BLUE, lw=1.6, label="Gaussian")
    ax.plot(x, lo, color=GREEN, lw=1.6, ls="--", label="Lorentzian")
    ax.plot(x, pv, color=ORANGE, lw=1.6, ls=":", label="pseudo-Voigt, η = 0.5")
    bL = float(pv_integral_breadth(w, 1.0))
    ax.add_patch(plt.Rectangle((-bL / 2, 0), bL, 1.0, fill=False, ec=GREY, lw=0.9, ls="-."))
    ax.annotate("", xy=(-w / 2, 0.5), xytext=(w / 2, 0.5), arrowprops=dict(arrowstyle="<->", color=INK, lw=0.9))
    ax.text(0, 0.53, "FWHM", ha="center", va="bottom", fontsize=9, color=INK)
    ax.text(bL / 2 + 0.08, 0.86, "same area and height\nas the Lorentzian:\nwidth = integral breadth β",
            ha="left", va="top", fontsize=9, color=GREY)
    ax.set_xlabel("distance from the peak centre / FWHM")
    ax.set_ylabel("intensity / peak height")
    ax.set_xlim(-4, 4)
    ax.set_ylim(0, 1.08)
    ax.legend(loc="upper left")
    ax.set_title("Three peaks of one FWHM: the Lorentzian has the longest tails")
    _save(fig, out, "profiles.png")

    # 2. size and strain broadening against angle, in 2θ and in reciprocal units
    lam = 0.1540562
    tt = np.linspace(10, 140, 400)
    th = np.radians(tt / 2)
    L, e = 30.0, 0.002
    b_size = np.degrees(lam / (L * np.cos(th)))
    b_strain = np.degrees(4 * e * np.tan(th))
    ds = 2 * np.sin(th) / lam
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(FIG_W, FIG_H * 0.95))
    a1.plot(tt, b_size, color=BLUE, lw=1.6, label="size, 30 nm")
    a1.plot(tt, b_strain, color=VERM, lw=1.6, ls="--", label="strain, 0.2 %")
    a1.set_xlabel("2θ / °")
    a1.set_ylabel("integral breadth β / ° 2θ")
    a1.legend(loc="upper left")
    a1.set_title("In 2θ: both grow with angle")
    a2.plot(ds, np.full_like(ds, 1 / L), color=BLUE, lw=1.6, label="size: 1/L")
    a2.plot(ds, 2 * e * ds, color=VERM, lw=1.6, ls="--", label="strain: 2e d*")
    a2.set_xlabel("d* (= 2 sin θ / λ) / nm⁻¹")
    a2.set_ylabel("β* (= β cos θ / λ) / nm⁻¹")
    a2.legend(loc="upper left")
    a2.set_title("In reciprocal units: they differ")
    for a in (a1, a2):
        a.margins(x=0.02)
        a.set_ylim(bottom=0)
    fig.tight_layout(w_pad=2.0)
    _save(fig, out, "size_strain_angle.png")

    # 3. rods: the h0l plane of reciprocal space for R-3m on hexagonal axes, where -h + l = 3n
    from matplotlib.patches import Ellipse
    fig, ax = plt.subplots(figsize=(FIG_W, FIG_H * 1.25))
    sx = 1.6                                   # horizontal spacing of the rows, drawn wider than true scale
    for h in range(4):
        sharp = h % 3 == 0                     # here k = 0, so h - k = 3n means h = 0 or 3
        for l in range(0, 9):
            if (-h + l) % 3:
                continue
            if sharp:
                ax.plot(h * sx, l, "o", color=BLUE, ms=6, zorder=3)
            else:
                ax.add_patch(Ellipse((h * sx, l), 0.22, 1.3, color=VERM, alpha=0.85, lw=0, zorder=2))
    h0, l0 = 2, 5
    ax.annotate("", xy=(h0 * sx, l0), xytext=(0, 0), arrowprops=dict(arrowstyle="->", color=INK, lw=1.2,
                                                                    shrinkA=0, shrinkB=6))
    ax.text(h0 * sx * 0.55 + 0.15, l0 * 0.55 - 0.2, "d*", fontsize=10, color=INK)
    ang = np.linspace(np.pi / 2, np.arctan2(l0, h0 * sx), 30)
    ax.plot(1.3 * np.cos(ang), 1.3 * np.sin(ang), color=INK, lw=0.8)
    ax.text(0.28, 1.55, "φ", fontsize=10, color=INK)
    ax.annotate("", xy=(-0.8, 8.8), xytext=(-0.8, -0.3), arrowprops=dict(arrowstyle="->", color=GREY, lw=0.9))
    ax.text(-0.95, 8.8, "c*", ha="right", va="top", fontsize=10, color=GREY)
    for h, txt, col in ((0, "00l\nsharp", BLUE), (1, "10l\nrods", VERM), (2, "20l\nrods", VERM),
                        (3, "30l\nsharp", BLUE)):
        ax.text(h * sx, -1.0, txt, ha="center", va="top", fontsize=9, color=col)
    ax.set_xlim(-1.6, 3 * sx + 0.8)
    ax.set_ylim(-2.6, 9.2)
    ax.axis("off")
    ax.set_title("Layer-sliding faults stretch the h − k ≠ 3n points into rods along c*")
    _save(fig, out, "rods.png")


def data_figures(out, prof, strain, size, p3):
    """The app's own plots of the worked examples, at the guide's size."""
    plt = _style()
    from volva import plots
    from matplotlib.figure import Figure

    def save(name, fn, h=FIG_H * 1.25):
        fig = Figure(figsize=(FIG_W, h))
        fn(fig)
        fig.savefig(os.path.join(out, name), dpi=FIG_DPI, bbox_inches="tight", facecolor="white",
                    metadata={"Software": None})

    os.makedirs(out, exist_ok=True)
    i311 = min(range(len(strain.peaks)), key=lambda i: abs(strain.peaks[i].two_theta - 56.3))
    save("ex_pattern.png", lambda f: plots.plot_pattern(f, strain))
    save("ex_peak.png", lambda f: plots.plot_peak(f, strain, i311))
    save("ex_instrument.png", lambda f: plots.plot_instrument(f, prof, strain), h=FIG_H * 1.6)
    save("ex_sizes.png", lambda f: plots.plot_sizes(f, strain), h=FIG_H * 1.5)
    for key in ("wh", "voigt_wh", "hw", "monshi"):
        save(f"ex_{key}.png", lambda f, k=key: plots.plot_linear(f, strain, k))
    save("ex_comparison.png", lambda f: plots.plot_comparison(f, strain), h=FIG_H * 1.3)
    save("ex_size_only_wh.png", lambda f: plots.plot_linear(f, size, "wh"))
    save("ex_p3_pattern.png", lambda f: plots.plot_pattern(f, p3))
    save("ex_p3_faults.png", lambda f: plots.plot_faults(f, p3, single=True))
    plt.close("all")


def make_p3_example():
    """The layered example: a synthetic P3 pattern with stacking faults, made as tests/gui_smoke.py makes it."""
    sys.path.insert(0, os.path.join(ROOT, "tests"))
    import synth
    t, y, _ = synth.layered_pattern(P3_SPEC["cell"], P3_SPEC["space_group"], Lc=20, Lab=40, B_rod=0.02, seed=2,
                                    tt=np.arange(10, 125, 0.02))
    path = os.path.join(EX, P3_FILE)
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write("# SYNTHETIC P3 layered oxide (a 2.89, c 16.8 Å, R-3m), Cu Ka1/Ka2, Poisson noise; tests/synth.py "
                "layered_pattern(Lc=20 nm, Lab=40 nm, B_rod=0.02 nm^-1, seed=2). Not reference data.\n")
        for a, b in zip(t, y):
            f.write(f"{a:.4f} {b:.0f}\n")
    return path


def compute(values_path, fig_dir):
    if not os.path.exists(os.path.join(EX, P3_FILE)):
        make_p3_example()
    prof, strain, size, p3 = analyses()
    v = compute_values(prof, strain, size, p3)
    with open(values_path, "w", encoding="utf-8", newline="\n") as f:
        json.dump(v, f, indent=1, sort_keys=True, ensure_ascii=False)
        f.write("\n")
    explanatory_figures(fig_dir)
    data_figures(fig_dir, prof, strain, size, p3)
    return v
