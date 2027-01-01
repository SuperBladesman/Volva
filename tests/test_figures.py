"""Exported figures: printed size, text, lines, colours, legends and source data (figures.py)."""

import csv
import os
import re

import numpy as np
import pytest

pytest.importorskip("matplotlib")
from matplotlib.backends.backend_agg import FigureCanvasAgg  # noqa: E402
from matplotlib.collections import PathCollection  # noqa: E402
from matplotlib.colors import to_rgb  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.text import Text  # noqa: E402

from longstone import figures, plots  # noqa: E402
from longstone.cli import main  # noqa: E402
from longstone.instrument import InstrumentProfile  # noqa: E402
from longstone.io import load_pattern  # noqa: E402
from longstone.pipeline import run_analysis  # noqa: E402

HERE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "examples")


@pytest.fixture(scope="module")
def res():
    return run_analysis(load_pattern(os.path.join(HERE, "SYNTHETIC_CeO2_Lvol34nm_strain0.106pc.xy")),
                   InstrumentProfile.load(os.path.join(HERE, "SYNTHETIC_LaB6_profile.json")))


NAMES = [k for k in figures.FIGURES if k != "faults"]


def _visible_text(fig):
    """The text that is drawn: matplotlib also keeps labels for ticks beyond the limits."""
    unseen = set()
    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            drawn = axis._update_ticks()
            for t in axis.get_major_ticks() + axis.get_minor_ticks():
                if t not in drawn:
                    unseen |= {t.label1, t.label2}
    return [t for t in fig.findobj(Text) if t.get_visible() and t.get_text().strip() and t not in unseen]


@pytest.mark.parametrize("journal", list(figures.SPECS))
@pytest.mark.parametrize("name", NAMES)
def test_size_text_and_lines(res, name, journal):
    spec = figures.SPECS[journal]
    fig = figures.build(name, res, journal)
    w = fig.get_figwidth() * 25.4
    assert w == pytest.approx(spec.single_mm if figures.FIGURES[name].width == "single" else spec.double_mm)
    assert fig.get_figheight() * 25.4 <= 225
    FigureCanvasAgg(fig).draw()
    for t in _visible_text(fig):
        assert 7.0 <= t.get_fontsize() <= 9.0, t.get_text()
        assert t.get_gid() != "note"
    for line in fig.findobj(Line2D):
        if line.get_linestyle() != "None" and line.axes is not None:
            assert 0.5 <= line.get_linewidth() <= 1.0
    for ax in fig.axes:
        assert not any(g.get_visible() for g in ax.get_xgridlines() + ax.get_ygridlines())


@figures.print_fonts()
def _check_text(fig):
    """No label off the page and none over another."""
    FigureCanvasAgg(fig).draw()
    r = fig.canvas.get_renderer()
    boxes = []
    for t in _visible_text(fig):
        b = t.get_window_extent(r)
        if b.width and b.height:
            boxes.append((t.get_text(), b))
    W, H = fig.canvas.get_width_height()
    drawn = [(s, b) for s, b in boxes if b.x1 > 0 and b.x0 < W]
    for s, b in drawn:
        assert b.x0 >= -1 and b.x1 <= W + 1 and b.y0 >= -1 and b.y1 <= H + 1, s
    for i, (s, a) in enumerate(drawn):
        for u, b in drawn[i + 1:]:
            dx = min(a.x1, b.x1) - max(a.x0, b.x0)
            dy = min(a.y1, b.y1) - max(a.y0, b.y0)
            assert dx < 2 or dy < 2, (s, u)


def _contrast(a, b):
    def lum(c):
        v = [x / 12.92 if x <= 0.03928 else ((x + 0.055) / 1.055) ** 2.4 for x in to_rgb(c)]
        return 0.2126 * v[0] + 0.7152 * v[1] + 0.0722 * v[2]
    hi, lo = sorted((lum(a), lum(b)), reverse=True)
    return (hi + 0.05) / (lo + 0.05)


@pytest.mark.parametrize("name", NAMES)
def test_marks_stand_out_on_white(res, name):
    fig = figures.build(name, res)
    allowed = {to_rgb(c) for c in (plots.INK, plots.MUTED, plots.BLUE, plots.VERM, plots.GREEN, plots.ORANGE, plots.PINK,
                                   plots.NAVY, plots.GREY)}
    for ax in fig.axes:
        for line in ax.lines:
            assert to_rgb(line.get_color()) in allowed
            assert _contrast(line.get_color(), "white") >= 3
        for c in ax.collections:
            if isinstance(c, PathCollection):
                for f in c.get_facecolors():
                    assert _contrast(f[:3], "white") >= 3


def test_files(res, tmp_path):
    from PIL import Image
    fig = figures.build("voigt_wh", res, "nature")
    for ext in figures.FORMATS:
        figures.save(fig, str(tmp_path / f"f.{ext}"), "x")
    pdf = (tmp_path / "f.pdf").read_bytes()
    assert b"/Type3" not in pdf and b"/TrueType" in pdf or b"/CIDFontType2" in pdf      # text stays editable
    assert "<text" in (tmp_path / "f.svg").read_text(encoding="utf-8")
    for ext in ("png", "tiff"):
        im = Image.open(tmp_path / f"f.{ext}")
        assert float(im.info["dpi"][0]) == pytest.approx(600, abs=0.5)
        assert im.size[0] / 600 * 25.4 == pytest.approx(89, abs=0.1)
    assert Image.open(tmp_path / "f.tiff").tag_v2[259] == 5      # LZW


def _example(name, profile=True, **kw):
    from longstone.pipeline import AnalysisSettings
    return run_analysis(load_pattern(os.path.join(HERE, name)),
                        InstrumentProfile.load(os.path.join(HERE, "SYNTHETIC_LaB6_profile.json")) if profile else None,
                        AnalysisSettings(**kw))


P3 = dict(phases=[{"cell": [2.89, 2.89, 16.8, 90, 90, 120], "space_group": "R -3 m", "name": "P3"}], stacking="abc")


@pytest.fixture(scope="module")
def cases(res):
    """A strained sample, a faulted layered one with indices, one at the resolution limit, one with no profile."""
    return {"ceo2": res, "p3": _example("SYNTHETIC_P3_faulted.xy", **P3), "sharp": _example("SYNTHETIC_LaB6_standard.xy"),
            "bare": _example("SYNTHETIC_CeO2_Lvol34nm.xy", profile=False)}


@pytest.mark.parametrize("font", ["first choice", "DejaVu Sans"])             # DejaVu is what is always there, and wide
@pytest.mark.parametrize("case", ["ceo2", "p3", "sharp", "bare"])
def test_every_case_draws_cleanly(cases, case, font, monkeypatch):
    """Whatever the result holds: something is drawn, and no text is off the page or over other text."""
    if font != "first choice":
        monkeypatch.setattr(figures, "FONTS", [font])
    r = cases[case]
    for name, f in figures.FIGURES.items():
        if not f.available(r):
            continue
        for journal in ("rsc", "iucr"):
            fig = figures.build(name, r, journal)
            on_screen = plots.Figure(figsize=(10, 6))
            f.draw(on_screen, r)
            for a, b in zip(fig.axes, on_screen.axes):           # nothing is lost on the way to print
                assert len(a.lines) == len(b.lines) and bool(a.get_xlabel()) == bool(b.get_xlabel())
                assert bool(a.get_ylabel()) == bool(b.get_ylabel()) and len(a.get_xticks()) > 1
            if name == "comparison":
                named = [t.get_text() for t in _visible_text(fig)]
                assert "Halder–Wagner" in named and "Scherrer" in named
            assert any(ax.lines or ax.collections for ax in fig.axes), name
            _check_text(fig)
            assert f.caption(r) and len(list(f.data(r)[1])) > 0, name


@pytest.mark.parametrize("xmax", [118, 121, 123, 124.5, 125.5, 129])
def test_no_tick_runs_off_the_page(res, xmax):
    """Wherever the axis ends, as after a zoom."""
    def draw(f, r):
        plots.plot_sizes(f, r)
        f.axes[0].set_xlim(24, xmax)
    for journal in figures.SPECS:
        _check_text(figures.build("sizes", res, journal, draw=draw))
        _check_text(figures.build("instrument", res, journal, draw=lambda f, r: (
            plots.plot_instrument(f, r.profile, r), [a.set_xlim(8, xmax) for a in f.axes])))


def test_legends_say_only_what_is_drawn(cases):
    cap = {c: {k: f.caption(r) for k, f in figures.FIGURES.items() if f.available(r)} for c, r in cases.items()}
    p3 = cases["p3"].stacking
    assert p3.breadth.startswith("total")
    assert "Total sample breadth against" in cap["p3"]["faults"] and "total_breadth_per_nm" in figures._data_faults(cases["p3"])[0]
    assert "cross-strain" not in cap["p3"]["faults"]
    assert "along the c axis" in cap["p3"]["comparison"] and "the size reported" not in cap["p3"]["comparison"]
    sharp = cap["sharp"]
    assert "stars" in sharp["pattern"] and "upright ticks" not in sharp["pattern"]
    assert "triangles, lower bounds" in sharp["sizes"] and "filled circles" not in sharp["sizes"]
    assert "Error bars" not in sharp["sizes"]
    assert all("instrument calibration" not in c for c in cap["bare"].values())
    assert "No instrument profile" in cap["bare"]["wh"] and "instrument" not in cap["bare"]
    assert "No instrument profile" not in cap["ceo2"]["wh"]


def test_fault_legend_names_every_term(cases):
    import dataclasses
    r = cases["p3"]
    st = dataclasses.replace(r.stacking, cross_in_fit=True, strain_in_fit=True, breadth="Lorentzian parts")
    c = figures.FIGURES["faults"].caption(dataclasses.replace(r, stacking=st))
    assert "cross-strain term" in c and "diagonal crosses" in c and "Lorentzian part of the sample breadth" in c


def test_eps_band_is_pale(res, tmp_path):
    figures.save(figures.build("wh", res), str(tmp_path / "f.eps"))
    fills = re.findall(r"^([\d.]+) ([\d.]+) ([\d.]+) setrgbcolor", (tmp_path / "f.eps").read_text("latin-1"), re.M)
    assert any(min(map(float, f)) > 0.8 and min(map(float, f)) < 1 for f in fills)


def test_legends(res):
    for name in NAMES:
        c = figures.FIGURES[name].caption(res)
        assert not re.search(r"\b(blue|green|red|orange|olive|navy|grey|brown|colou?r)\b", c, re.I), name
        if name != "pattern":
            assert "n = " in c or "13 reflections" in c, name
            assert "standard uncertainty" in c or "standard deviation" in c, name
    assert "95 % confidence" in figures.FIGURES["wh"].caption(res)


def test_source_data_is_what_is_plotted(res, tmp_path):
    p = str(tmp_path / "d.csv")
    figures.write_data("wh", res, p)
    rows = list(csv.reader(line for line in open(p, encoding="utf-8") if not line.startswith("#")))
    x, y = np.array([r[:2] for r in rows[1:]], float).T
    line = figures.build("wh", res).axes[0].lines[0]
    assert np.allclose(x, line.get_xdata(), rtol=1e-5) and np.allclose(y, line.get_ydata(), rtol=1e-5)
    figures.write_data("pattern", res, p)
    rows = list(csv.reader(line for line in open(p, encoding="utf-8") if not line.startswith("#")))[1:]
    full = [r for r in rows if r[3]]
    assert len(rows) == len(res.two_theta) and len(full) > 500
    assert all(abs(float(r[1]) - float(r[3]) - float(r[4])) < 0.1 for r in full)


@pytest.mark.parametrize("size", [(5.4, 3.3), (5.4, 5.3), (7, 4), (10.3, 5), (14, 8)])
def test_legend_clears_the_data_at_any_size(res, size):
    """In the window and the guide too: the legends of the pattern and instrument plots lie above the data."""
    from matplotlib.figure import Figure
    for draw in (lambda f: plots.plot_pattern(f, res), lambda f: plots.plot_instrument(f, res.profile, res)):
        fig = Figure(figsize=size, dpi=100)
        draw(fig)
        canvas = FigureCanvasAgg(fig)
        canvas.draw()
        ax = fig.axes[0]
        box = ax.get_legend().get_window_extent(canvas.get_renderer())
        for line in ax.lines:
            xy = line.get_transform().transform(np.column_stack([np.asarray(line.get_xdata(), float),
                                                                 np.asarray(line.get_ydata(), float)]))
            inside = (xy[:, 0] > box.x0) & (xy[:, 0] < box.x1) & (xy[:, 1] > box.y0 + 1) & (xy[:, 1] < box.y1)
            assert not inside.any(), (size, line.get_label())
    assert len(fig.axes) == 3                     # width, shape, sample / instrument


def test_overlapping_fits_draw_the_nearer_one():
    r = run_analysis(load_pattern(os.path.join(HERE, "SYNTHETIC_P3_faulted.xy")),
                     InstrumentProfile.load(os.path.join(HERE, "SYNTHETIC_LaB6_profile.json")))
    owner, shared = plots.fit_owner(r, r.two_theta)
    assert shared.any()
    centres = {}
    for f in r.fits:
        centres.setdefault(f.group_id, []).append(f.center)
    for i in np.flatnonzero(shared)[::20]:
        x = r.two_theta[i]
        best = min(min(abs(x - c) for c in v) for g, v in centres.items()
                   if any(f.group_id == g and f.data_x[0] <= x <= f.data_x[-1] for f in r.fits))
        assert min(abs(x - c) for c in centres[owner[i]]) == pytest.approx(best)
    assert "two fits overlap" in figures.FIGURES["pattern"].caption(r)


def test_command_line_journal(tmp_path):
    main(["analyse", os.path.join(HERE, "SYNTHETIC_CeO2_Lvol34nm_strain0.106pc.xy"), "--profile",
          os.path.join(HERE, "SYNTHETIC_LaB6_profile.json"), "-o", str(tmp_path), "--journal", "rsc",
          "--figure-formats", "pdf", "svg"])
    names = os.listdir(tmp_path / "figures")
    assert sum(n.endswith(".pdf") for n in names) == 8 and not any(n.endswith(".png") for n in names)
    assert sum(n.endswith(".svg") for n in names) == 8 and sum(n.endswith("_data.csv") for n in names) == 8
    assert any(n.endswith("_legends.txt") for n in names)
