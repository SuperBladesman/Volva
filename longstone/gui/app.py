"""
Longstone desktop application (PySide6).

Run from Anaconda Prompt:   python -m longstone
"""

from __future__ import annotations

import ctypes
import html
import os
import sys
import traceback
import warnings

import numpy as np
from PySide6.QtCore import QEvent, QObject, QSettings, Qt, QThread, QTimer, Signal
from PySide6.QtGui import QAction, QActionGroup, QColor, QFontDatabase, QIcon, QKeySequence, QShortcut
from PySide6.QtWidgets import (QApplication, QCheckBox, QComboBox, QDialog, QDockWidget, QDoubleSpinBox, QFileDialog, QFormLayout, QFrame,
                               QGroupBox, QHBoxLayout, QHeaderView, QLabel, QLineEdit, QMainWindow,
                               QMessageBox, QPlainTextEdit, QProgressBar, QPushButton, QScrollArea, QSpinBox,
                               QSplitter, QTableWidget, QTableWidgetItem, QTabWidget, QTextBrowser, QVBoxLayout,
                               QWidget)

import matplotlib
matplotlib.use("QtAgg")
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT  # noqa: E402
from matplotlib.figure import Figure  # noqa: E402

from .. import __version__  # noqa: E402
from .. import constants as C  # noqa: E402
from .. import figures, plots, updates  # noqa: E402
from ..figures import FORMATS  # noqa: E402
from ..instrument import InstrumentProfile, calibrate_from_standard, monochromatic  # noqa: E402
from ..io import LoadError, load_pattern  # noqa: E402
from ..wording import count  # noqa: E402
from ..pipeline import AnalysisSettings, rerun_methods, resolve_wavelength, run_analysis  # noqa: E402
from ..methods import ASSUMPTIONS, _bound  # noqa: E402
from ..citation import citation  # noqa: E402
from ..report import methods_text, text_report, write_bundle  # noqa: E402
from ..typeset import hm, rich  # noqa: E402
from .panels import ElidedLabel, GuidePane, RichCombo, RichHeader, radiation_text, short_verdict, soft, verdict_tip, PhasesDialog, ResultsView, StepCard, label  # noqa: E402
from .theme import LEVEL_TEXT, THEME_NAMES, THEMES, chip_style, stylesheet  # noqa: E402

A = ASSUMPTIONS
# which part of the guide explains each tab (#77); docs/guide/src holds the anchors
TAB_HELP = {"Results": "tab-results", "Reflections": "tab-reflections", "Pattern": "tab-pattern", "Peak": "tab-peak",
            "Gallery": "tab-gallery", "Faults": "tab-faults", "Instrument": "tab-instrument",
            "Size by reflection": "tab-sizes", "Williamson-Hall": "tab-wh", "Voigt W-H": "tab-vwh",
            "Halder-Wagner": "tab-hw", "Monshi": "tab-monshi", "Comparison": "tab-comparison", "Report": "tab-report",
            "Log": "tab-log"}

TAB_TIPS = {
    "Reflections": "Every fitted reflection: untick to exclude it, type an hkl label, double-click to see the fit. "
                   "Status and family come from indexing and the stacking model.",
    "Results": "The key numbers; with a stacking model, the fault plot, what decided the verdict and the "
               "families; then every finding, the six methods and the Methods text. The verdict is in the strip above",
    "Pattern": "The whole pattern with the background, the fitted profile and the peaks used. Residuals are "
               "(obs − calc) / σ: almost all noise lies within the ±3σ lines, and a misfit stands out of them",
    "Peak": "One reflection at a time, with its fit and its residuals in σ. Alt+← and Alt+→ step through them; "
            "so does moving through the peak table",
    "Gallery": "Every fitted reflection at a glance",
    "Instrument": "The instrument profile from the standard: width, shape and the sample/instrument breadth ratio",
    "Size by reflection": f"Scherrer sizes (assumes {A['scherrer']}) and single-line Voigt sizes and strains "
                          f"(assumes {A['single_line']}) for each reflection",
    "Williamson-Hall": f"Williamson–Hall. Assumes {A['wh']}",
    "Voigt W-H": f"Voigt Williamson–Hall. Assumes {A['voigt_wh']}",
    "Halder-Wagner": f"Halder–Wagner. Assumes {A['hw']}",
    "Monshi": f"Monshi–Scherrer. Assumes {A['monshi']}",
    "Faults": "With a stacking model: excess Lorentzian breadth against |l|/(c d*), which faulting makes a line "
              "through the origin, and breadths against the angle to c* with the size model",
    "Comparison": "Size and strain from every method side by side. Their assumptions differ, so agreement "
                  "between them is informative",
    "Report": "The full text report, as exported",
    "Log": "What was done, step by step",
}


LEVEL_STYLE = {
    "critical": ("CRITICAL", "#b00020"),
    "warning": ("WARNING", "#8a5a00"),
    "info": ("NOTE", "#1f4e79"),
    "ok": ("OK", "#1b5e20"),
}


# ---------------------------------------------------------------------------
class Worker(QObject):
    finished = Signal(object)
    failed = Signal(str)
    progress = Signal(str)

    def __init__(self, fn, *args, **kwargs):
        super().__init__()
        self.fn, self.args, self.kwargs = fn, args, kwargs

    def run(self):
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                out = self.fn(*self.args, **self.kwargs)
            self.finished.emit(out)
        except Exception:
            self.failed.emit(traceback.format_exc())


class PlotTab(QWidget):
    def __init__(self, draw, parent=None, extra=None):
        super().__init__(parent)
        self.draw_fn = draw
        self.fig = Figure(figsize=(9, 5.5), dpi=100, facecolor="white")
        self.canvas = FigureCanvasQTAgg(self.fig)
        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 8, 0, 0)
        card = QFrame()
        card.setObjectName("plotcard")      # plots stay on white whatever the theme
        outer.addWidget(card)
        lay = QVBoxLayout(card)
        lay.setContentsMargins(8, 6, 8, 8)
        top = QHBoxLayout()
        self.toolbar = NavigationToolbar2QT(self.canvas, self)
        for a in self.toolbar.actions():
            if a.text() == "Save":              # File > Save current figure makes one fit for a journal
                self.toolbar.removeAction(a)
        top.addWidget(self.toolbar)
        if extra is not None:
            top.addWidget(extra)
        top.addStretch()
        lay.addLayout(top)
        lay.addWidget(self.canvas, 1)

    def zoomed(self):
        """Whether the axes have been zoomed or moved since the plot was drawn."""
        return any(a.get_xlim() != x or a.get_ylim() != y for a, (x, y) in zip(self.fig.axes, self._drawn))

    def redraw(self):
        try:
            self.draw_fn(self.fig)
        except Exception as e:  # never let a plot crash the app
            plots._empty(self.fig, f"Plot error: {e}")
        self._drawn = [(a.get_xlim(), a.get_ylim()) for a in self.fig.axes]
        self.canvas.draw_idle()


# ---------------------------------------------------------------------------
def open_settings(org="UniversityOfSheffield", new="Longstone", old="Volva"):
    """The saved settings (theme, last folder, last profile), copied from Völva's the first time."""
    qs = QSettings(org, new)
    if not qs.value("copied_from_volva", False, type=bool):
        was = QSettings(org, old)
        was.setFallbacksEnabled(False)
        for key in was.allKeys():
            if not qs.contains(key):
                qs.setValue(key, was.value(key))
        qs.setValue("copied_from_volva", True)
    return qs


class TabGroup(QTabWidget):
    """Related views under one of the main tabs. It stays on the view last used."""

    def __init__(self, tip):
        super().__init__()
        self.setObjectName("views")
        self.tip = tip


class RailScroll(QScrollArea):
    """Scrolls the workflow steps up and down only: always as wide as the steps need, whatever font, display
    scaling or theme changes that width, so nothing is cut off at the side."""

    def __init__(self, content):
        super().__init__()
        self.setWidgetResizable(True)
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.setWidget(content)
        content.installEventFilter(self)
        self._fit()

    def _fit(self):
        bar = self.verticalScrollBar().sizeHint().width()
        self.setMinimumWidth(self.widget().minimumSizeHint().width() + bar + 2)

    def eventFilter(self, obj, event):
        if obj is self.widget() and event.type() in (QEvent.LayoutRequest, QEvent.Show, QEvent.FontChange,
                                                     QEvent.StyleChange, QEvent.Polish):
            self._fit()
        return super().eventFilter(obj, event)


class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle(f"Longstone {__version__}: crystallite size and strain")
        self._fit_screen(1500, 950)
        self.qs = open_settings()
        self.pattern = None
        self.profile = None
        self.profile_path = ""
        self.result = None
        self.peak_index = 0
        self._thread = None
        self.dlg_update = None
        self.installer = ""             # a checked installer for main() to start after the window closes
        self._table_updating = False
        self._rerun_timer = QTimer(self, singleShot=True, interval=250, timeout=self._rerun)
        self.theme = str(self.qs.value("theme", "dark"))
        self.phases, self.ranges, self.range_reasons = [], [], []
        self.peak_choices = []          # ticks and labels changed by hand, kept through Analyse (#75)
        self.stacking, self.stacking_breadth = "none", "total"

        self._build_menu()
        self._build_ui()
        self.apply_theme(self.theme)
        self._autoload_profile()
        self._refresh_all()

    # ------------------------------------------------------------------ UI
    def _fit_screen(self, width, height):
        """Open at this size if the screen has room for it, and maximised if not (a laptop, or a display scaled
        to 125 % or more), so that the Analyse button is never below the edge."""
        room = self.screen().availableGeometry().size()
        if width > room.width() or height + 40 > room.height():         # 40 for the title bar
            self.resize(min(width, int(0.9 * room.width())), min(height, int(0.85 * room.height())))
            self.setWindowState(Qt.WindowMaximized)
        else:
            self.resize(width, height)

    def _build_menu(self):
        m = self.menuBar().addMenu("&File")
        for text, slot, key in [
            ("&New analysis (keep the instrument profile)", self.new_analysis, QKeySequence.New),
            (None, None, None),
            ("&Open sample pattern…", self.open_pattern, QKeySequence.Open),
            ("&New instrument profile from a standard…", self.new_profile, None),
            ("&Load instrument profile…", self.load_profile, None),
            ("&Save instrument profile…", self.save_profile, None),
            (None, None, None),
            ("&Export results…", self.export_results, QKeySequence("Ctrl+E")),
            ("Save current &figure…", self.save_figure, QKeySequence.Save),
            (None, None, None),
            ("&Quit", self.close, QKeySequence.Quit),
        ]:
            if text is None:
                m.addSeparator()
                continue
            a = QAction(text, self)
            a.triggered.connect(slot)
            if key is not None:
                a.setShortcut(key)
            m.addAction(a)
        e = self.menuBar().addMenu("&Edit")
        self.act_methods = QAction("Copy &methods text", self)
        self.act_methods.setShortcut(QKeySequence("Ctrl+Shift+C"))
        self.act_methods.setToolTip("Copy a Methods paragraph describing this analysis, with the version, DOI and citation")
        self.act_methods.triggered.connect(self.copy_methods_text)
        e.addAction(self.act_methods)
        a = QAction("&Phases, stacking and excluded ranges…", self)
        a.setShortcut(QKeySequence("Ctrl+P"))
        a.triggered.connect(self.edit_phases)
        e.addAction(a)
        v = self.menuBar().addMenu("&View")
        menu = v.addMenu("&Colour scheme")
        group = QActionGroup(self)
        self.act_themes = {}
        for key, text in THEME_NAMES.items():
            a = QAction(text, self, checkable=True)
            a.setChecked(key == self.theme)
            a.triggered.connect(lambda _=False, key=key: self.apply_theme(key))
            group.addAction(a)
            menu.addAction(a)
            self.act_themes[key] = a
        self.act_resid = QAction("&Fit the residual axis to the data", self, checkable=True)
        self.act_resid.setToolTip("Residuals are shown as (obs − calc) / σ on a fixed ±5σ axis; tick to widen it "
                                  "to the largest residual")
        self.act_resid.setChecked(self.qs.value("resid_fit_axis", False, type=bool))
        self.act_resid.toggled.connect(self._resid_axis_changed)
        v.addAction(self.act_resid)
        h = self.menuBar().addMenu("&Help")
        a = QAction("Explain this tab", self)
        a.setShortcut(QKeySequence("F1"))
        a.setToolTip("Open the part of the Longstone guide that explains the tab you are on")
        a.triggered.connect(self.explain_tab)
        h.addAction(a)
        a = QAction("Longstone &guide", self)
        a.triggered.connect(lambda: self.show_guide("contents"))
        h.addAction(a)
        h.addSeparator()
        a = QAction("Check for &updates…", self)
        a.setToolTip("Ask GitHub whether there is a newer version. Longstone only does this when you choose it")
        a.triggered.connect(self.check_for_updates)
        h.addAction(a)
        a = QAction("About Longstone", self)
        a.triggered.connect(self.about)
        h.addAction(a)

    def _group(self, title):
        g = QGroupBox(title)
        f = QFormLayout(g)
        f.setLabelAlignment(Qt.AlignRight)
        return g, f

    def _build_ui(self):
        split = QSplitter(Qt.Horizontal)
        self.setCentralWidget(split)

        # ---------------- the workflow rail
        left = QWidget()
        left.setObjectName("page")
        lv = QVBoxLayout(left)
        lv.setSpacing(10)

        self.card_inst = c = StepCard(1, "Instrument profile")
        self.lbl_profile = QLabel("None loaded")
        self.lbl_profile.setWordWrap(True)
        self.lbl_profile.setTextFormat(Qt.RichText)
        c.add(self.lbl_profile)
        row = QHBoxLayout()
        b1 = QPushButton("Load…")
        b1.setToolTip("Load an instrument profile saved earlier (.json): the usual case")
        b1.clicked.connect(self.load_profile)
        b2 = QPushButton("New from standard…")
        b2.setToolTip("Make a profile from a line-profile standard (e.g. NIST SRM 660c LaB₆) measured with the "
                      "same optics: once per instrument set-up")
        b2.clicked.connect(self.new_profile)
        for b in (b1, b2):
            row.addWidget(b)
        c.add(row)
        lv.addWidget(c)
        self._build_calibration_dialog()

        self.card_sample = c = StepCard(2, "Sample pattern")
        self.lbl_sample = QLabel("No pattern loaded")
        self.lbl_sample.setWordWrap(True)
        c.add(self.lbl_sample)
        b = QPushButton("Open pattern…")
        b.clicked.connect(self.open_pattern)
        c.add(b)
        rr = QHBoxLayout()
        self.chk_range = QCheckBox("Limit 2θ to")
        self.sp_tmin = QDoubleSpinBox(decimals=2, minimum=1, maximum=179, value=15)
        self.sp_tmax = QDoubleSpinBox(decimals=2, minimum=1, maximum=179, value=140)
        self._setting_range = False
        for sp in (self.sp_tmin, self.sp_tmax):
            sp.valueChanged.connect(self._range_edited)
        rr.addWidget(self.chk_range)
        rr.addWidget(self.sp_tmin, 1)
        rr.addWidget(QLabel("–"))
        rr.addWidget(self.sp_tmax, 1)
        c.add(rr)
        lv.addWidget(c)

        self.card_phases = c = StepCard(3, "Phases")
        self.lbl_phases = label("None: every fitted peak is used, without hkl labels")
        c.add(self.lbl_phases)
        b = QPushButton("Edit phases and stacking…")
        b.setToolTip("Index against CIFs or cells, exclude 2θ ranges and turn on the stacking-fault analysis (Ctrl+P)")
        b.clicked.connect(self.edit_phases)
        c.add(b)
        lv.addWidget(c)

        self.card_settings = c = StepCard(4, "Settings")
        f = QFormLayout()
        f.setLabelAlignment(Qt.AlignRight)
        self.cmb_wl = RichCombo(radiation_text)
        self.cmb_wl.addItems(list(C.WAVELENGTHS) + ["From file", "Custom"])
        self.cmb_wl.currentTextChanged.connect(self._wl_changed)
        f.addRow("Radiation:", self.cmb_wl)
        self.sp_ka1 = QDoubleSpinBox(decimals=7, minimum=0.01, maximum=1.0, singleStep=1e-4, value=0.1540562)
        self.sp_ka2 = QDoubleSpinBox(decimals=7, minimum=0.01, maximum=1.0, singleStep=1e-4, value=0.1544390)
        self.sp_ka1.setEnabled(False)
        self.sp_ka2.setEnabled(False)
        self.lbl_wl = QLabel(rich("Kα1 / Kα2 / nm:"))
        self.lbl_wl.setTextFormat(Qt.RichText)
        f.addRow(self.lbl_wl, self._hbox(self.sp_ka1, self.sp_ka2))
        self.chk_doublet = QCheckBox("Fit the Kα₂ component")
        self.chk_doublet.setChecked(True)
        f.addRow(self.chk_doublet)
        self.cmb_size = RichCombo()
        self.cmb_size.addItems(list(C.SIZE_CONVENTIONS) + ["Custom K"])
        self.cmb_size.currentTextChanged.connect(self._k_changed)
        f.addRow("Size reported as:", self.cmb_size)
        self.sp_k = QDoubleSpinBox(decimals=3, minimum=0.5, maximum=3.0, singleStep=0.01, value=1.0)
        self.sp_k.setEnabled(False)
        self.sp_k.valueChanged.connect(self._k_changed)
        f.addRow("Custom K:", self.sp_k)
        self._settings_form = f
        f.setRowVisible(self.sp_k, False)            # shown only when 'Custom K' is chosen
        self.chk_bg_auto = QCheckBox("Automatic")
        self.chk_bg_auto.setChecked(True)
        self.sp_bg = QDoubleSpinBox(decimals=2, minimum=0.2, maximum=15, singleStep=0.1, value=2.0, suffix="°")
        self.sp_bg.setEnabled(False)
        self.chk_bg_auto.toggled.connect(lambda on: self.sp_bg.setEnabled(not on))
        f.addRow("Background half-width:", self._hbox(self.chk_bg_auto, self.sp_bg))
        self.sp_prom = QDoubleSpinBox(decimals=1, minimum=2, maximum=100, value=C.DEFAULT_PROMINENCE_SIGMA, suffix=" σ")
        self.sp_prom.setToolTip("A feature is a peak candidate if its net area above a local baseline is at least "
                                "this many standard deviations of the counting noise (5 is a good default)")
        f.addRow("Detection threshold:", self.sp_prom)
        self.sp_r2 = QDoubleSpinBox(decimals=3, minimum=0.5, maximum=0.999, singleStep=0.01, value=C.DEFAULT_MIN_R2)
        f.addRow("Minimum fit R²:", self.sp_r2)
        self.sp_ratio = QDoubleSpinBox(decimals=2, minimum=1.05, maximum=3, singleStep=0.05,
                                       value=C.DEFAULT_RESOLUTION_RATIO)
        self.sp_ratio.setToolTip("β_obs/β_inst below this: reflection is near the resolution limit. If most are, only a lower bound is reported")
        f.addRow("Resolution limit:", self.sp_ratio)
        c.add(f)
        lv.addWidget(c)

        lv.addWidget(label("Every setting and file checksum goes into the session file when you export.", "muted"))
        lv.addStretch(1)
        # the Analyse button stays in view below the scrolling steps
        self.btn_run = QPushButton("Analyse")
        self.btn_run.setObjectName("primary")
        self.btn_run.setToolTip("Run the analysis with these settings (Ctrl+R)")
        self.btn_run.clicked.connect(self.analyse)
        QShortcut(QKeySequence("Ctrl+R"), self, activated=self.analyse)
        self.progress = QProgressBar()
        self.progress.setRange(0, 0)
        self.progress.setVisible(False)

        # boxes side by side may be narrower than Qt suggests, which allows for more digits than they hold
        for sp, w in ((self.sp_tmin, 84), (self.sp_tmax, 84), (self.sp_ka1, 104), (self.sp_ka2, 104), (self.sp_bg, 84)):
            sp.setMinimumWidth(w)
        for cb in (self.cmb_standard, self.cmb_wl, self.cmb_size):
            cb.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
            cb.setMinimumContentsLength(14)
        self.rail_scroll = scroll = RailScroll(left)
        rail = QWidget()
        rail.setObjectName("page")
        rv = QVBoxLayout(rail)
        rv.setContentsMargins(0, 0, 0, 8)
        rv.setSpacing(6)
        rv.addWidget(scroll, 1)
        bar = QWidget()
        bv = QVBoxLayout(bar)
        bv.setContentsMargins(12, 0, 12, 0)
        bv.addWidget(self.btn_run)
        bv.addWidget(self.progress)
        rv.addWidget(bar)
        self.rail, self.rail_content = rail, left
        split.addWidget(rail)

        # ---------------- main area: title, verdict strip and the tabs
        top = QWidget()
        top.setObjectName("page")
        tv = QVBoxLayout(top)
        tv.setContentsMargins(8, 8, 8, 0)
        self.lbl_title = ElidedLabel("Longstone", "h1")
        tv.addWidget(self.lbl_title)
        self.strip = QFrame()
        self.strip.setObjectName("verdict")
        sh = QHBoxLayout(self.strip)
        self.strip_chip = QLabel("")
        sh.addWidget(self.strip_chip, 0, Qt.AlignVCenter)         # a label, however tall the headline beside it
        self.strip_text = label("", "headline")
        sh.addWidget(self.strip_text, 1)
        self.btn_open_results = b = QPushButton("Open results →")
        b.clicked.connect(lambda: self.show_view("Results"))
        sh.addWidget(b)
        tv.addWidget(self.strip)
        self.tabs = QTabWidget()
        self.btn_help = QPushButton("?")
        self.btn_help.setToolTip("Explain this tab (F1): open the Longstone guide at the section about it")
        self.btn_help.setAccessibleName("Explain this tab")
        self.btn_help.setFixedWidth(30)
        self.btn_help.clicked.connect(self.explain_tab)
        self.tabs.setCornerWidget(self.btn_help, Qt.TopRightCorner)
        tv.addWidget(self.tabs, 1)
        split.addWidget(top)
        split.setStretchFactor(1, 1)
        split.setChildrenCollapsible(False)
        self.main_split = split
        split.setSizes([480, 1020])

        self.txt_result = QTextBrowser()
        self.results_view = ResultsView(self.txt_result)
        self.refl_tab = QWidget()
        self.refl_tab.setObjectName("page")
        # every view by name; those that belong together share a main tab
        self.views = {"Results": self.results_view, "Reflections": self.refl_tab}
        self.plot_tabs = {}
        self.group_pattern = TabGroup("The fits against the data: the whole pattern, one peak at a time, or all at once")
        self.group_methods = TabGroup("The six methods: side by side, then each with its own plot and assumptions")
        self.group_record = TabGroup("The text report, and what was done step by step")
        self.tabs.addTab(self.refl_tab, "Reflections")
        self.tabs.addTab(self.results_view, "Results")
        self.tabs.addTab(self.group_pattern, "Pattern")
        self.tabs.addTab(self.group_methods, "Methods")

        def add(name, fn, extra=None, group=self.tabs, text=""):
            t = PlotTab(fn, extra=extra)
            self.views[name] = self.plot_tabs[name] = t
            group.addTab(t, text or name)

        add("Pattern", lambda fg: plots.plot_pattern(fg, self.result, **self._resid_args()) if self.result else
            (plots.plot_raw(fg, self.pattern) if self.pattern else plots._empty(fg, "Open a pattern")),
            group=self.group_pattern, text="Whole pattern")
        nav = QWidget()
        nl = QHBoxLayout(nav)
        nl.setContentsMargins(0, 0, 0, 0)
        bp = QPushButton("◀")
        bp.setToolTip("Previous reflection (Alt+←)")
        bp.setAccessibleName("Previous reflection")
        bp.clicked.connect(lambda: self._step_peak(-1))
        bn = QPushButton("▶")
        bn.setToolTip("Next reflection (Alt+→)")
        bn.setAccessibleName("Next reflection")
        bn.clicked.connect(lambda: self._step_peak(1))
        self.lbl_peak = QLabel("")
        for w in (bp, self.lbl_peak, bn):
            nl.addWidget(w)
        add("Peak", lambda fg: plots.plot_peak(fg, self.result, self.peak_index, **self._resid_args()), extra=nav,
            group=self.group_pattern)
        add("Gallery", lambda fg: plots.plot_gallery(fg, self.result), group=self.group_pattern)
        add("Faults", lambda fg: plots.plot_faults(fg, self.result))
        add("Instrument", lambda fg: plots.plot_instrument(fg, self.profile, self.result))
        m = self.group_methods
        add("Comparison", lambda fg: plots.plot_comparison(fg, self.result), group=m)
        add("Size by reflection", lambda fg: plots.plot_sizes(fg, self.result), group=m)
        add("Monshi", lambda fg: plots.plot_linear(fg, self.result, "monshi"), group=m, text="Monshi–Scherrer")
        add("Williamson-Hall", lambda fg: plots.plot_linear(fg, self.result, "wh"), group=m, text="Williamson–Hall")
        add("Voigt W-H", lambda fg: plots.plot_linear(fg, self.result, "voigt_wh"), group=m, text="Voigt W–H")
        add("Halder-Wagner", lambda fg: plots.plot_linear(fg, self.result, "hw"), group=m, text="Halder–Wagner")
        mono = QFontDatabase.systemFont(QFontDatabase.FixedFont)
        self.txt_report = QPlainTextEdit(readOnly=True)
        self.txt_report.setFont(mono)
        self.group_record.addTab(self.txt_report, "Report")
        self.txt_log = QPlainTextEdit(readOnly=True)
        self.txt_log.setFont(mono)
        self.group_record.addTab(self.txt_log, "Log")
        self.tabs.addTab(self.group_record, "Record")
        self.views.update({"Report": self.txt_report, "Log": self.txt_log})
        for name, w in self.views.items():
            g = self._tabs_of(w)
            g.setTabToolTip(g.indexOf(w), TAB_TIPS[name])
        for g in (self.group_pattern, self.group_methods, self.group_record):
            self.tabs.setTabToolTip(self.tabs.indexOf(g), g.tip)
            g.currentChanged.connect(self._tab_changed)
        self.tabs.setCurrentWidget(self.results_view)
        self.tabs.currentChanged.connect(self._tab_changed)
        self.btn_open_results.setVisible(self.current_view() != "Results")

        gl = QVBoxLayout(self.refl_tab)
        gl.setContentsMargins(4, 8, 4, 4)
        hdr = QHBoxLayout()
        self.lbl_counts = label("", "muted")
        hdr.addWidget(self.lbl_counts, 1)
        for text, fn in [("All", lambda: self._set_all(True)), ("None", lambda: self._set_all(False)),
                         ("Only clean", self._only_clean)]:
            b = QPushButton(text)
            b.clicked.connect(fn)
            hdr.addWidget(b)
        gl.addLayout(hdr)
        self.table = QTableWidget(0, 10)
        self.table.setHorizontalHeader(RichHeader(self.table))
        self.table.setHorizontalHeaderLabels(["Use", "2θ / °", "hkl", "Status", "Family", "FWHM / °", "η",
                                              "β_obs / β_inst", "Size / nm", "Flags"])
        self.table.verticalHeader().setVisible(False)
        self.table.setAlternatingRowColors(True)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Interactive)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.setToolTip("Untick to exclude a reflection; type an hkl label; double-click to see the peak")
        self.table.itemChanged.connect(self._table_changed)
        self.table.cellDoubleClicked.connect(self._table_dbl)
        gl.addWidget(self.table)

        for key, d in (("Alt+Left", -1), ("Alt+Right", 1)):
            QShortcut(QKeySequence(key), self, activated=lambda d=d: self._step_peak(d, show=True))
        self.table.currentCellChanged.connect(self._table_current)
        self.statusBar().showMessage("Ready")

    def apply_theme(self, name):
        """Dark (default) or light chrome; plots stay on white."""
        self.theme = name if name in THEMES else "dark"
        self.qs.setValue("theme", self.theme)
        app = QApplication.instance()
        if app is not None:
            app.setStyleSheet(stylesheet(self.theme))
        if hasattr(self, "act_themes"):
            self.act_themes[self.theme].setChecked(True)
        if hasattr(self, "results_view"):
            self._update_cards()
            self._refresh_all()

    def edit_phases(self):
        d = PhasesDialog(self.phases, self.ranges, self.range_reasons, self.stacking, self.stacking_breadth,
                         start_dir=self._dir(), parent=self)
        if d.exec():
            self.phases, self.ranges, self.range_reasons, self.stacking, self.stacking_breadth = d.values()
            self._update_cards()
            if self.result is not None:
                self.statusBar().showMessage("Phases changed: press Analyse to index again.")

    def _update_cards(self):
        """The status line of each step card."""
        th = self.theme
        self.card_inst.set_status("loaded" if self.profile else "none: sizes are lower bounds",
                                  ok=True if self.profile else False, theme=th)
        self.card_sample.set_status("loaded" if self.pattern else "", ok=True if self.pattern else None, theme=th)
        if self.phases:
            from ..cif import phase_from_spec
            from ..stacking import stacking_kind
            parts = []
            first_phase, first_kind = None, None
            for i, spec in enumerate(self.phases):
                try:
                    ph = phase_from_spec(spec)
                    if i == 0:
                        first_phase, first_kind = ph, stacking_kind(ph)
                    parts.append(f"{'<b>' if i == 0 else ''}{html.escape(soft(ph.name))} · {hm(ph.space_group)}"
                                 f"{'</b>' if i == 0 else ''}")
                except Exception as e:
                    parts.append(f"{html.escape(soft(spec.get('cif') or spec.get('name') or spec))}: "
                                 f"{html.escape(soft(e))}")
            st = {"none": "off", "auto": "from the space group", "abc": "ABC", "two-layer": "two-layer"}[self.stacking]
            txt = "<br>".join(parts) + f"<br>Stacking analysis: <b>{st}</b>"
            if self.stacking == "none" and first_kind:
                txt += (f" <span style='color:{THEMES[self.theme]['accent']}'>({hm(first_phase.space_group)} "
                        f"allows {first_kind} stacking: switch it on under Edit phases and stacking)</span>")
            if self.ranges:
                txt += f"<br>{count(len(self.ranges), 'excluded range')}"
            self.lbl_phases.setText(txt)
            self.card_phases.set_status(count(len(self.phases), "phase"), ok=True, theme=th)
        else:
            self.lbl_phases.setText("None: every fitted peak is used, without hkl labels"
                                    + (f"<br>{count(len(self.ranges), 'excluded range')}" if self.ranges else ""))
            self.card_phases.set_status("optional", ok=None, theme=th)
        self.card_settings.set_status("", ok=None, theme=th)

    @staticmethod
    def _hbox(*ws):
        w = QWidget()
        h = QHBoxLayout(w)
        h.setContentsMargins(0, 0, 0, 0)
        for x in ws:
            h.addWidget(x)
        return w

    # ------------------------------------------------------------------ helpers
    def log(self, text):
        self.txt_log.appendPlainText(text)

    def settings(self) -> AnalysisSettings:
        s = AnalysisSettings(
            wavelength=self.cmb_wl.currentText(),
            custom_ka1=self.sp_ka1.value(), custom_ka2=self.sp_ka2.value(), custom_ratio=0.5,
            doublet=self.chk_doublet.isChecked(),
            bg_half_width=None if self.chk_bg_auto.isChecked() else self.sp_bg.value(),
            prominence_sigma=self.sp_prom.value(), min_r2=self.sp_r2.value(),
            resolution_ratio=self.sp_ratio.value(),
            two_theta_min=self.sp_tmin.value() if self.chk_range.isChecked() else None,
            two_theta_max=self.sp_tmax.value() if self.chk_range.isChecked() else None,
            phases=[dict(p) for p in self.phases], excluded_ranges=[list(r) for r in self.ranges],
            excluded_reasons=list(self.range_reasons), stacking=self.stacking,
            stacking_breadth=self.stacking_breadth, peak_choices=[dict(c) for c in self.peak_choices])
        if self.cmb_size.currentText() == "Custom K":
            s.k_custom = self.sp_k.value()
        else:
            s.size_convention = self.cmb_size.currentText()
        return s

    def _busy(self, on, msg=""):
        self.btn_run.setEnabled(not on)
        self.progress.setVisible(on)
        if msg:
            self.statusBar().showMessage(msg)

    def _start(self, fn, done, *args, **kw):
        if self._thread is not None:
            return
        self._thread = QThread(self)
        self._worker = Worker(fn, *args, **kw)
        self._worker.moveToThread(self._thread)
        self._thread.started.connect(self._worker.run)
        self._worker.finished.connect(done)
        self._worker.failed.connect(self._failed)
        self._worker.finished.connect(self._cleanup)
        self._worker.failed.connect(self._cleanup)
        self._thread.start()

    def closeEvent(self, e):
        """Let a running analysis finish before the window goes, so that its thread is not destroyed mid-run."""
        self._rerun_timer.stop()
        self._rerun_pending = False
        if self._thread is not None:
            self.statusBar().showMessage("Finishing the running analysis…")
            self._thread.quit()
            self._thread.wait()
        if self.dlg_update is not None:
            self.dlg_update.close()
        super().closeEvent(e)

    def _cleanup(self, *_):
        if self._thread:
            self._thread.quit()
            self._thread.wait()
        self._thread = None
        self._busy(False)

    def _failed(self, tb):
        self.log(tb)
        QMessageBox.critical(self, "Longstone", "The operation failed. Details are in the Log tab.\n\n"
                             + tb.strip().splitlines()[-1])

    def _running(self) -> bool:
        """While an analysis runs, the pattern and the instrument profile stay as it was given them, so that its
        result is never shown beside another sample's name."""
        if self._thread is None:
            return False
        self.statusBar().showMessage("An analysis is running; wait for it to finish.")
        return True

    def _dir(self):
        """Where file windows open: the last folder used, but never inside the application, which an update
        replaces."""
        last = str(self.qs.value("last_dir", "") or "")
        if getattr(sys, "frozen", False):
            app = os.path.normcase(os.path.dirname(os.path.abspath(sys.executable)))
            if (os.path.normcase(os.path.abspath(last or app)) + os.sep).startswith(app + os.sep):
                last = ""
        return last or os.path.expanduser("~")

    # ------------------------------------------------------------------ actions
    def open_pattern(self):
        if self._running():
            return
        fp, _ = QFileDialog.getOpenFileName(self, "Open sample pattern", self._dir(),
                                            "Diffraction data (*.xy *.xye *.txt *.dat *.csv *.asc *.xrdml *.cif);;All files (*)")
        if not fp:
            return
        self.qs.setValue("last_dir", os.path.dirname(fp))
        self._load_pattern_file(fp)

    def new_analysis(self, confirm: bool = True):
        """Start again: clear the pattern, phases, stacking, excluded ranges, 2θ limit and results. The instrument
        profile and the settings stay, as a lab keeps them from one sample to the next."""
        if self._running():
            return
        if confirm and (self.result is not None or self.pattern is not None):
            if QMessageBox.question(self, "New analysis",
                                    "Clear the pattern, phases and results? The instrument profile and settings "
                                    "are kept. Export first if you want to keep these results.") != QMessageBox.Yes:
                return
        self._rerun_timer.stop()
        self._rerun_pending = False
        self.pattern, self.result, self.peak_index = None, None, 0
        self.phases, self.ranges, self.range_reasons = [], [], []
        self.peak_choices = []
        self.stacking, self.stacking_breadth = "none", "total"
        self._setting_range = True
        self.chk_range.setChecked(False)
        self.sp_tmin.setValue(15.0)
        self.sp_tmax.setValue(140.0)
        self._setting_range = False
        if self.cmb_wl.currentText() == "From file":
            self.cmb_wl.setCurrentText("Cu Ka")
        self._show_file_wavelength()
        self.lbl_sample.setText("No pattern loaded")
        self._fill_table()
        self._refresh_all()
        self.log("New analysis: pattern, phases and results cleared; instrument profile kept.")
        self.statusBar().showMessage("Ready for a new pattern (Ctrl+O)")

    def _range_edited(self, *_):
        """Typing a 2θ limit applies it: the box is ticked (not when Longstone sets the fields itself)."""
        if not self._setting_range:
            self.chk_range.setChecked(True)

    def _show_file_wavelength(self):
        """With radiation 'From file', show the file's wavelengths; monochromatic radiation has no Kα2 to fit."""
        p = self.pattern
        mono = False
        if self.cmb_wl.currentText() == "From file" and p is not None and p.wavelength:
            wl = p.wavelength
            self.sp_ka1.setValue(wl["ka1"])
            self.sp_ka2.setValue(wl.get("ka2", wl["ka1"]))
            mono = monochromatic(wl)
        if mono:
            self.chk_doublet.setChecked(False)
            self.chk_doublet.setText("Fit the Kα₂ component (none: monochromatic radiation)")
        else:
            self.chk_doublet.setText("Fit the Kα₂ component")
        self.chk_doublet.setEnabled(not mono)
        self.sp_ka2.setVisible(not mono)          # one wavelength, shown once
        self.lbl_wl.setText("<i>λ</i> / nm:" if mono else rich("Kα1 / Kα2 / nm:"))

    def _load_pattern_file(self, fp):
        if self._running():
            return
        try:
            self.pattern = load_pattern(fp)
        except LoadError as e:
            QMessageBox.warning(self, "Could not load", str(e))
            return
        self._rerun_timer.stop()             # an edit still waiting belongs to the pattern just replaced
        self._rerun_pending = False
        p = self.pattern
        self.result = None
        self.peak_choices = []          # choices belong to the pattern they were made on
        txt = f"{p.name}\n{len(p.two_theta)} points, {p.two_theta.min():.2f}–{p.two_theta.max():.2f}°, step {p.step:.4f}°"
        if p.wavelength:
            self.cmb_wl.setCurrentText("From file")
            wl = p.wavelength
            txt += (f"\nWavelength from file: {wl['ka1']:.6f} nm (monochromatic)" if monochromatic(wl) else
                    f"\nWavelength from file: Kα1 {wl['ka1']:.6f} nm, Kα2 {wl['ka2']:.6f} nm")
        self._show_file_wavelength()
        if not self.chk_range.isChecked():
            # offer the pattern's own range, so that typing a limit starts from it
            self._setting_range = True
            self.sp_tmin.setValue(float(np.floor(p.two_theta.min() * 100) / 100))
            self.sp_tmax.setValue(float(np.ceil(p.two_theta.max() * 100) / 100))
            self._setting_range = False
        first, _, rest = soft(txt).partition("\n")         # the file name as given; the rest typeset
        self.lbl_sample.setText(html.escape(first) + "<br>" + rich(rest).replace("\n", "<br>"))
        for k, v in p.meta.items():
            if k.startswith("warning"):
                self.log("⚠ " + v)
            elif k.startswith("note"):
                self.log(v)
        self.log(f"Loaded {p.path}")
        self._refresh_all()
        self.show_view("Pattern")

    def _build_calibration_dialog(self):
        """New from standard: the standard, a note on the optics, and the standard's pattern."""
        d = self.dlg_cal = QDialog(self)
        d.setWindowTitle("New instrument profile from a standard")
        lay = QVBoxLayout(d)
        lay.addWidget(label("Longstone fits the peak widths and shapes of a line-profile standard measured with the same "
                            "optics as your samples, and uses them to remove the instrument's broadening. Do this "
                            "once per instrument set-up, save the profile with File ▸ Save instrument profile, and "
                            "load it for each sample."))
        self.lbl_cal_radiation = label("")
        lay.addWidget(self.lbl_cal_radiation)
        f = QFormLayout()
        self.cmb_standard = RichCombo()
        self.cmb_standard.addItems(list(C.STANDARDS))
        f.addRow("Standard:", self.cmb_standard)
        self.ed_note = QLineEdit()
        self.ed_note.setPlaceholderText("e.g. instrument, Cu, 1/4° divergence slit")
        f.addRow("Optics note:", self.ed_note)
        lay.addLayout(f)
        bb = QHBoxLayout()
        bb.addStretch()
        go = QPushButton("Choose the standard's pattern…")
        go.setObjectName("primary")
        go.clicked.connect(lambda: (d.accept(), self.calibrate()))
        no = QPushButton("Cancel")
        no.clicked.connect(d.reject)
        bb.addWidget(go)
        bb.addWidget(no)
        lay.addLayout(bb)

    def new_profile(self):
        if self._running():
            return
        self._prepare_new_profile()
        self.dlg_cal.exec()

    def _prepare_new_profile(self):
        wl = self.cmb_wl.currentText()
        if wl not in C.WAVELENGTHS:              # From file or Custom: say which wavelength that is
            wl_txt = f"{wl.lower()}, " + (f"λ {self.sp_ka1.value():.6f} nm" if not self.chk_doublet.isEnabled() else
                                          f"Kα1 {self.sp_ka1.value():.6f} nm")
        else:
            wl_txt = wl
        dbl = "Kα₂ fitted" if self.chk_doublet.isChecked() and self.chk_doublet.isEnabled() else "no Kα₂"
        self.lbl_cal_radiation.setText(f"Radiation: {radiation_text(wl_txt)}, {rich(dbl)} (as set under Settings; the "
                                       "standard must have been measured with it).")

    def calibrate(self):
        fp, _ = QFileDialog.getOpenFileName(self, "Open line-profile standard pattern", self._dir(),
                                            "Diffraction data (*.xy *.xye *.txt *.dat *.csv *.asc *.xrdml *.cif);;All files (*)")
        if not fp:
            return
        if self._running():                  # a re-run can start behind the file dialog
            return
        try:
            pat = load_pattern(fp)
        except LoadError as e:
            QMessageBox.warning(self, "Could not load", str(e))
            return
        s = self.settings()
        if s.wavelength == "From file" and not pat.wavelength:
            QMessageBox.warning(self, "No wavelength in the file",
                                f"{pat.name} records no wavelength, and a profile must not rest on a guessed one. "
                                "Choose the radiation under Settings first.")
            return
        wl = resolve_wavelength(s, pat)
        self._busy(True, "Calibrating instrument profile…")
        self._start(calibrate_from_standard, self._calibrated, pat, wl, doublet=s.doublet,
                    standard=self.cmb_standard.currentText(), note=self.ed_note.text())

    def _calibrated(self, out):
        prof, log, fits, bg = out
        self.log("\n".join(log))
        if prof is None:
            self.statusBar().showMessage("Calibration failed: see the Log tab.")
            QMessageBox.warning(self, "Calibration failed", "Too few usable standard peaks. See the Log tab.")
            return
        self.profile = prof
        n_used = sum(1 for q in prof.peaks if q.get("used", True))
        self.statusBar().showMessage(
            f"Instrument profile calibrated from {prof.source_file} ({n_used} peaks"
            f"{', with warnings' if prof.warnings else ''}). Not yet saved.")
        self.profile_path = ""
        if self.result is not None:
            self.result = None
        self._show_profile()
        self._refresh_all()
        self.show_view("Instrument")
        msg = prof.summary()
        if prof.warnings:
            QMessageBox.warning(self, "Calibration warnings", msg)
        if QMessageBox.question(self, "Save profile", "Save this instrument profile for future sessions?") \
                == QMessageBox.Yes:
            self.save_profile()

    def load_profile(self):
        if self._running():
            return
        fp, _ = QFileDialog.getOpenFileName(self, "Load instrument profile", self._dir(), "Longstone profile (*.json)")
        if fp:
            self._load_profile_file(fp)

    def _load_profile_file(self, fp, quiet=False):
        if self._running():
            return
        try:
            self.profile = InstrumentProfile.load(fp)
        except Exception as e:
            if not quiet:
                QMessageBox.warning(self, "Could not load profile", str(e))
            return
        self.profile_path = fp
        self.qs.setValue("last_profile", fp)
        self.log(f"Instrument profile loaded: {fp}\n{self.profile.summary()}")
        self.result = None
        self._show_profile()
        self._refresh_all()
        self.statusBar().showMessage(self._profile_status(fp, "Loaded instrument profile"))

    def _profile_status(self, fp, prefix):
        msg = f"{prefix}: {os.path.basename(fp)}"
        if self.profile is not None and self.profile.profile_model != "total":
            msg += ": made with the Völva 4.1.0 model, so make a new one from the standard"
        return msg

    def _autoload_profile(self):
        fp = self.qs.value("last_profile", "")
        if fp and os.path.isfile(fp):
            self._load_profile_file(fp, quiet=True)
            if self.profile is not None:
                self.statusBar().showMessage(self._profile_status(fp, "Loaded last instrument profile"))

    def save_profile(self):
        if self.profile is None:
            QMessageBox.information(self, "Longstone", "No instrument profile to save.")
            return
        base = os.path.splitext(self.profile.source_file)[0] + "_profile.json"
        fp, _ = QFileDialog.getSaveFileName(self, "Save instrument profile", os.path.join(self._dir(), base),
                                            "Longstone profile (*.json)")
        if not fp:
            return
        if self.ed_note.text() and not self.profile.note:
            self.profile.note = self.ed_note.text()
        self.profile.save(fp)
        self.profile_path = fp
        self.qs.setValue("last_profile", fp)
        self._show_profile()
        self.log(f"Saved instrument profile: {fp}")
        self.statusBar().showMessage(f"Instrument profile saved: {os.path.basename(fp)}")

    def _show_profile(self):
        p = self.profile
        if p is None:
            self.lbl_profile.setText("None loaded")       # the card's status says what that means
            return
        rng = f"{p.two_theta_range[0]:.0f}–{p.two_theta_range[1]:.0f}°"
        std = "" if p.standard in p.name else f"{p.standard}, "      # the name often carries it already
        t = (f"{p.name}\nNominal parameters (no calibration pattern), {rng}, created {p.created[:10]}"
             if p.is_nominal else f"{p.name}\n{std}{rng}, {len(p.peaks)} peaks, created {p.created[:10]}")
        if p.note:
            t += f"\n{p.note}"
        if p.warnings:
            t += f"\n⚠ {count(len(p.warnings), 'warning')}: see the Log tab"
        self.lbl_profile.setText(rich(soft(t)).replace("\n", "<br>"))

    def analyse(self):
        if self._running():
            return
        if self.pattern is None:
            QMessageBox.information(self, "Longstone", "Open a sample pattern first.")
            return
        if self.profile is None:
            r = QMessageBox.question(
                self, "No instrument profile",
                "No instrument profile is loaded, so instrumental broadening cannot be removed and every size "
                "will be a lower bound.\n\nAnalyse anyway?")
            if r != QMessageBox.Yes:
                return
        s = self.settings()
        self._busy(True, "Analysing…")
        self._start(run_analysis, self._analysed, self.pattern, self.profile, s)

    def _analysed(self, res):
        self.result = res
        self.peak_choices = [dict(c) for c in res.settings.peak_choices]
        self.peak_index = 0
        self.log("\n".join(res.log))
        for w in res.warnings:
            self.log("⚠ " + w)
        self._fill_table()
        self._refresh_all()
        self.show_view("Results")
        kept = len(res.settings.peak_choices)
        done = "Analysis finished" + (f", keeping {count(kept, 'choice')} made by hand in the Reflections table"
                                      if kept else "")
        self.statusBar().showMessage(f"{done}. {verdict_tip(res)}." if res.interpretation else done)

    def _rerun(self):
        if self.result is None:
            return
        use, hkl = [], []
        for i in range(self.table.rowCount()):
            use.append(self.table.item(i, 0).checkState() == Qt.Checked)
            hkl.append(self.table.item(i, 2).text().strip())
        s = self.result.settings
        s2 = self.settings()
        s.size_convention, s.k_custom = s2.size_convention, s2.k_custom
        s.peak_choices = [dict(c) for c in self.peak_choices]
        if self.result.stacking is None and getattr(s, "stacking", "none") == "none":
            rerun_methods(self.result, use=use, hkl=hkl, settings=s)
            self._reran(self.result)
            return
        # the family fit and fault analysis take seconds: off the GUI thread, as Analyse is
        if self._thread is not None:
            self._rerun_pending = True
            return
        self._busy(True, "Updating the analysis…")
        self._start(rerun_methods, self._reran, self.result, use=use, hkl=hkl, settings=s)

    def _reran(self, res):
        if res is not self.result:           # the result it updated has been cleared
            return
        self._fill_table(keep_state=True)
        self._refresh_all()
        if self.result.interpretation:
            self.statusBar().showMessage(f"Updated. {verdict_tip(self.result)}.")
        if getattr(self, "_rerun_pending", False):
            self._rerun_pending = False
            QTimer.singleShot(0, self._rerun)

    def copy_methods_text(self):
        if self.result is None:
            QMessageBox.information(self, "Longstone", "Analyse a pattern first: the text describes that analysis.")
            return
        # plain text only: a QMimeData set from Python crashes PySide6 6.12 at exit unless cleared first (#74)
        QApplication.clipboard().setText(methods_text(self.result))
        self.statusBar().showMessage("Methods text and citation copied to the clipboard.", 8000)

    def export_results(self):
        if self.result is None:
            QMessageBox.information(self, "Longstone", "Nothing to export yet.")
            return
        d = QFileDialog.getExistingDirectory(self, "Choose a folder for the results", self._dir())
        if not d:
            return
        QApplication.setOverrideCursor(Qt.WaitCursor)
        try:
            paths = write_bundle(self.result, d, journal=self.journal())
        finally:
            QApplication.restoreOverrideCursor()
        self.log("Exported:\n  " + "\n  ".join(paths))
        QMessageBox.information(self, "Exported", f"{len(paths)} files written to\n{d}")

    def save_figure(self):
        w = self.views[self.current_view()]
        if not isinstance(w, PlotTab):
            QMessageBox.information(self, "Longstone", "Select a plot tab first.")
            return
        view = self.current_view()
        if not self.can_print(view):
            QMessageBox.information(self, "Longstone", "There is nothing on this plot to save yet.")
            return
        from .figure_dialog import FigureDialog
        d = FigureDialog(self.current_view(), self.journal(), self)
        if d.exec() != QDialog.Accepted:
            return
        self.qs.setValue("journal", d.journal())
        base = os.path.splitext(self.pattern.name if self.pattern else "longstone")[0]
        ext = d.format()
        fp, _ = QFileDialog.getSaveFileName(
            self, "Save figure", os.path.join(self._dir(), f"{base}_{self.current_view().replace(' ', '_')}.{ext}"),
            f"{FORMATS[ext]} (*.{ext})")
        if fp:
            if os.path.splitext(fp)[1].lower().lstrip(".") not in (*FORMATS, "tif"):
                fp = f"{fp}.{ext}"
            try:
                figures.save(self.printed_figure(view, d.journal(), d.width(), d.keep_zoom()), fp, base)
            except OSError as e:
                QMessageBox.warning(self, "Longstone", f"Could not save the figure. If it is open in another program, "
                                                       f"close it there and try again.\n\n{e}")
                return
            self.log(f"Saved figure: {fp}")

    VIEW_FIGURES = {"Pattern": "pattern", "Comparison": "comparison", "Size by reflection": "sizes", "Monshi": "monshi",
                    "Williamson-Hall": "wh", "Voigt W-H": "voigt_wh", "Halder-Wagner": "hw", "Instrument": "instrument",
                    "Faults": "faults"}

    def can_print(self, view):
        if view == "Instrument" and self.result is None:
            return self.profile is not None
        if self.result is None:
            return False
        if view in ("Peak", "Gallery"):
            return bool(self.result.peaks)
        return bool(figures.FIGURES[self.VIEW_FIGURES[view]].available(self.result))

    def journal(self):
        """The publisher whose figure sizes are used, as last chosen in Save figure."""
        j = str(self.qs.value("journal", figures.DEFAULT))
        return j if j in figures.SPECS else figures.DEFAULT

    def printed_figure(self, view, journal, width=None, keep_zoom=True):
        """The view redrawn for the page, with the same axis ranges as on screen if asked."""
        key = self.VIEW_FIGURES.get(view, view)
        tab = self.plot_tabs[view]
        def draw(f, _res):
            tab.draw_fn(f)
            if keep_zoom and tab.zoomed() and len(f.axes) == len(tab.fig.axes):
                for a, b in zip(f.axes, tab.fig.axes):
                    a.set_xlim(b.get_xlim())
                    a.set_ylim(b.get_ylim())
        # the pattern keeps the panels on show: residuals in σ below it, rather than the difference curve
        return figures.build(key, self.result, journal, width, draw=draw, letters=view != "Gallery")

    # ------------------------------------------------------------------ guide (#77)
    def _build_guide(self):
        self.guide = GuidePane()
        self.dock_guide = QDockWidget("Longstone guide", self)
        self.dock_guide.setObjectName("guide_dock")
        self.dock_guide.setWidget(self.guide)
        self.dock_guide.setAllowedAreas(Qt.LeftDockWidgetArea | Qt.RightDockWidgetArea)
        self.addDockWidget(Qt.RightDockWidgetArea, self.dock_guide)
        self.dock_guide.hide()

    def show_guide(self, anchor="contents"):
        if not hasattr(self, "dock_guide"):
            self._build_guide()
        self.guide.open(anchor)
        if not self.dock_guide.isVisible():
            self.dock_guide.show()
            self.resizeDocks([self.dock_guide], [max(560, self.width() // 3)], Qt.Horizontal)
        self.dock_guide.raise_()

    def explain_tab(self):
        self.show_guide(TAB_HELP.get(self.current_view(), "contents"))

    def check_for_updates(self):
        from .updates import UpdateDialog
        if self.dlg_update is not None and self.dlg_update.isVisible():
            self.dlg_update.raise_()
            self.dlg_update.activateWindow()
            return
        self.dlg_update = UpdateDialog(self)
        self.dlg_update.install.connect(self._install_update)
        self.dlg_update.show()

    def _install_update(self, path):
        """Close, and leave main() to start the installer once the window has gone."""
        if self._thread is not None:
            QMessageBox.information(self, "Longstone", "An analysis is running. Wait for it to finish, then try again.")
            return
        self.dlg_update.keep()
        self.installer = path
        self.close()

    def about(self):
        QMessageBox.about(self, "About Longstone",
                          f"<b>Longstone {__version__}</b><br>XRD crystallite size and microstrain analysis.<br><br>"
                          "Voigt-based instrumental correction, integral breadths, six complementary methods and "
                          "an explicit comparison of their assumptions.<br><br>"
                          f"To cite: {html.escape(citation())}<br><br>University of Sheffield. Released under the MIT licence. "
                          "Uses Qt through PySide6, under the LGPL version 3.")

    # ------------------------------------------------------------------ table
    def _fill_table(self, keep_state=False):
        res = self.result
        self._table_updating = True
        self.table.setRowCount(len(res.peaks) if res else 0)
        th = THEMES[self.theme]
        if res:
            K, lam = res.settings.K, res.wavelength["ka1"]
            fam = {}
            st = getattr(res, "stacking", None)
            if st is not None:
                fam = {r.label: (r.family, r.in_fit) for r in st.lines}
            counts = {}
            for i, p in enumerate(res.peaks):
                it = QTableWidgetItem()
                if p.status == "excluded range":       # the range decides; edit it under Phases
                    it.setFlags(Qt.ItemIsEnabled)
                    it.setToolTip("In an excluded range: change the ranges under Edit phases and stacking")
                else:
                    it.setFlags(Qt.ItemIsUserCheckable | Qt.ItemIsEnabled)
                it.setCheckState(Qt.Checked if p.use else Qt.Unchecked)
                self.table.setItem(i, 0, it)
                status = p.status or ("" if not res.settings.phases else "")
                counts[status or "not indexed"] = counts.get(status or "not indexed", 0) + 1
                f, infit = fam.get(p.hkl, ("", False))
                if p.resolution_limited:
                    b = _bound(p, K, lam)
                    size = f"> {b:.0f}" if np.isfinite(b) else "RL"
                else:
                    size = f"{K * lam / (p.beta_s * np.cos(p.theta)):.1f}" if p.beta_s > 0 else "—"
                # without a profile every row would say so, and the verdict already does
                flags = [x for x in p.flags + p.fit.flags
                         if not (res.profile is None and x == "no_instrument_correction")]
                ratio = f"{p.ratio:.2f}" if np.isfinite(p.ratio) else "—"
                vals = [f"{p.two_theta:.3f}", p.hkl, status + (", guided" if "guided" in p.fit.flags else ""),
                        f + (" (in fit)" if infit else ""), f"{p.fit.fwhm:.4f}", f"{p.fit.eta:.2f}",
                        ratio, size, ", ".join(x.replace("_", " ") for x in flags)]
                for j, v in enumerate(vals, start=1):
                    item = QTableWidgetItem(v)
                    if j == 2:
                        item.setFlags(Qt.ItemIsEnabled | Qt.ItemIsEditable | Qt.ItemIsSelectable)
                    else:
                        item.setFlags(Qt.ItemIsEnabled | Qt.ItemIsSelectable)
                    if j in (1, 5, 6, 7, 8):
                        item.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                    if j == 3 and status in ("composite", "ambiguous", "unindexed"):
                        item.setForeground(Qt.GlobalColor.black)
                        item.setBackground(QColor(th["flag_bg"]))
                    if j == 3 and status in ("composite", "ambiguous") and p.index_note:
                        item.setToolTip(p.index_note)
                    self.table.setItem(i, j, item)
            # widths from the contents plus room for the style sheet's cell padding, which Qt leaves out
            hdr = self.table.horizontalHeader()
            self.table.resizeColumnsToContents()
            for c in range(self.table.columnCount() - 1):
                hdr.resizeSection(c, hdr.sectionSize(c) + 18)
            if res.settings.phases or res.settings.excluded_ranges:
                self.lbl_counts.setText(f"{len(res.peaks)} fitted · " + " · ".join(f"{n} {k}" for k, n in counts.items()))
            else:
                self.lbl_counts.setText(f"{len(res.peaks)} fitted · not indexed (no phase given)")
        else:
            self.lbl_counts.setText("")
        i = self.tabs.indexOf(self.refl_tab)
        self.tabs.setTabText(i, f"Reflections ({len(res.peaks)})" if res else "Reflections")
        self._table_updating = False

    def _table_changed(self, item):
        if self._table_updating:
            return
        if item.column() in (0, 2):
            self._note_choice(item.row(), item.column())
            self._rerun_timer.start()

    def _note_choice(self, row, col):
        """Remember a tick or label changed by hand, so that a new analysis of this pattern keeps it (#75).
        Only a departure from what the analysis itself decided is a choice: ticking a peak back is not."""
        if self.result is None or not 0 <= row < len(self.result.peaks):
            return
        p = self.result.peaks[row]
        t = round(float(p.two_theta), 4)
        c = next((c for c in self.peak_choices if abs(c["two_theta"] - t) < 1e-6), None)
        if c is None:
            c = {"two_theta": t}
            self.peak_choices.append(c)
        key, val, auto = (("use", self.table.item(row, 0).checkState() == Qt.Checked, p.auto_use) if col == 0 else
                          ("hkl", self.table.item(row, 2).text().strip(), p.auto_hkl))
        if auto is not None and val == auto:
            c.pop(key, None)
        else:
            c[key] = val
        if set(c) == {"two_theta"}:
            self.peak_choices.remove(c)

    def _table_dbl(self, row, col):
        if col != 2:
            self.peak_index = row
            self.show_view("Peak")
            self._refresh_all()

    def _set_all(self, on):
        self._table_updating = True
        for i in range(self.table.rowCount()):
            if not self.table.item(i, 0).flags() & Qt.ItemIsUserCheckable:
                continue                       # in an excluded range
            self.table.item(i, 0).setCheckState(Qt.Checked if on else Qt.Unchecked)
            self._note_choice(i, 0)
        self._table_updating = False
        self._rerun()

    def _only_clean(self):
        if not self.result:
            return
        self._table_updating = True
        for i, p in enumerate(self.result.peaks):
            if p.status == "excluded range":
                continue
            bad = p.resolution_limited or any(f in p.fit.flags for f in ("overlapped", "eta_at_bound", "no_uncertainty"))
            self.table.item(i, 0).setCheckState(Qt.Unchecked if bad else Qt.Checked)
            self._note_choice(i, 0)
        self._table_updating = False
        self._rerun()

    # ------------------------------------------------------------------ refresh
    def _wl_changed(self, text):
        custom = text == "Custom"
        self.sp_ka1.setEnabled(custom)
        self.sp_ka2.setEnabled(custom)
        if text in C.WAVELENGTHS:
            self.sp_ka1.setValue(C.WAVELENGTHS[text]["ka1"])
            self.sp_ka2.setValue(C.WAVELENGTHS[text]["ka2"])
        if hasattr(self, "chk_doublet"):
            self._show_file_wavelength()
        if self.result is not None:
            self.statusBar().showMessage("Radiation changed: press Analyse to update.")

    def _k_changed(self, *_):
        custom = self.cmb_size.currentText() == "Custom K"
        self.sp_k.setEnabled(custom)
        self._settings_form.setRowVisible(self.sp_k, custom)
        if self.result is not None:
            self._rerun_timer.start()

    def _step_peak(self, d, show=False):
        if self.result and self.result.peaks:
            self.peak_index = int(np.clip(self.peak_index + d, 0, len(self.result.peaks) - 1))
            if self.table.currentRow() != self.peak_index:
                self._syncing = True
                self.table.setCurrentCell(self.peak_index, max(self.table.currentColumn(), 0))
                self._syncing = False
            if show and self.current_view() != "Peak":
                self.show_view("Peak")
            self._redraw_current()

    def _table_current(self, row, *_):
        """Moving through the peak table moves the Peak tab with it."""
        if getattr(self, "_syncing", False) or not self.result or not (0 <= row < len(self.result.peaks)):
            return
        if row != self.peak_index:
            self.peak_index = row
            if self.current_view() == "Peak":
                self._redraw_current()

    def _resid_axis_changed(self, on):
        self.qs.setValue("resid_fit_axis", bool(on))
        self._redraw_current()

    def _resid_args(self):
        on = self.act_resid.isChecked()
        return dict(fit_axis=on, hint="" if on else "View ▸ Fit the residual axis to the data")

    def _tabs_of(self, widget):
        """The row of tabs a view is in: the main one, or a group's."""
        return next((g for g in (self.group_pattern, self.group_methods, self.group_record) if g.indexOf(widget) >= 0),
                    self.tabs)

    def current_view(self):
        """The name of the view on show, whichever row of tabs it is in."""
        w = self.tabs.currentWidget()
        if isinstance(w, TabGroup):
            w = w.currentWidget()
        return next(name for name, x in self.views.items() if x is w)

    def show_view(self, name):
        w = self.views[name]
        g = self._tabs_of(w)
        g.setCurrentWidget(w)
        if g is not self.tabs:
            self.tabs.setCurrentWidget(g)

    def _tab_changed(self, _):
        self.btn_open_results.setVisible(self.current_view() != "Results")
        self._redraw_current()

    def _redraw_current(self):
        w = self.views[self.current_view()]
        if isinstance(w, PlotTab):
            w.redraw()
        if self.result and self.result.peaks:
            self.lbl_peak.setText(f"{self.peak_index + 1}/{len(self.result.peaks)}")

    def _refresh_all(self):
        self._render_result()
        self.results_view.show_result(self.result, self.theme)
        res = self.result
        th = THEMES[self.theme]
        name = res.pattern.name if res else (self.pattern.name if self.pattern else "")
        self.lbl_title.setText(name if name else f"Longstone {__version__}")
        if res is not None and res.interpretation is not None:
            it = res.interpretation
            self.strip_chip.setText(html.escape(short_verdict(self.result)))
            self.strip_chip.setToolTip(verdict_tip(self.result))
            self.strip_chip.setStyleSheet(chip_style(th, it.verdict_level))
            self.strip_text.setText(rich(it.headline))
            self.strip.setVisible(True)
        else:
            self.strip.setVisible(False)
        self._update_cards()
        if self.result:
            self.txt_report.setPlainText(text_report(self.result))
        else:
            self.txt_report.setPlainText("")
        self._redraw_current()

    def _render_result(self):
        res = self.result
        if res is None:
            self.txt_result.setHtml(
                "<ol><li><b>Instrument profile</b>: load a saved profile, or make one from a LaB<sub>6</sub> "
                "(SRM 660c) pattern measured with the same optics (<b>New from standard…</b>). "
                + ("<i>Loaded.</i>" if self.profile else "") + "</li>"
                "<li><b>Open</b> the sample pattern (.xy, .xye, .csv, .txt, .xrdml or powder CIF).</li>"
                "<li>Optionally, add the phase's CIF under <b>Phases</b>, to label hkl and, for a layered structure, "
                "analyse stacking faults.</li>"
                "<li>Press <b>Analyse</b>. Check the fits under <b>Pattern</b>; untick doubtful peaks in the "
                "Reflections tab.</li>"
                "<li>Read the verdict above the tabs and the <b>Results</b> tab: it compares the methods and says "
                "which assumptions hold.</li>"
                "<li><b>File ▸ Export results</b> writes the report, CSV tables, figures and a session file "
                "recording every setting and file checksum.</li></ol>")
            return
        it = res.interpretation
        t = THEMES[self.theme]
        lev = LEVEL_TEXT[self.theme]
        H = []        # the verdict and headline are in the strip, the families in their own card above
        if res.warnings:
            H.append("<h3>Setup warnings</h3><ul>")
            H += [f"<li style='color:{lev['warning']}'><b>WARNING</b> {rich(w)}</li>" for w in res.warnings]
            H.append("</ul>")
        H.append("<h3>What the methods say together</h3><table cellspacing='0' cellpadding='4'>")
        for f in it.findings:
            tag = LEVEL_STYLE.get(f.level, ("NOTE", ""))[0]
            col = lev.get(f.level, t["text"])
            H.append(f"<tr><td valign='top' style='color:{col};font-weight:bold'>{tag}</td>"
                     f"<td valign='top'><b>{rich(f.topic)}</b></td><td>{rich(f.text)}</td></tr>")
        H.append("</table><h3>Methods</h3>"
                 f"<table border='1' cellspacing='0' cellpadding='5' style='border-collapse:collapse;border-color:{t['divider']}'>"
                 f"<tr style='background:{t['band']}'><th>Method</th><th>{rich(res.settings.size_label)}</th>"
                 f"<th>Strain <i>e</i></th><th>{rich('R²')}</th><th><i>n</i></th><th>Comments</th></tr>")
        for r in res.methods.values():
            r2 = f"{r.r2:.3f}" if r.r2 is not None and np.isfinite(r.r2) else ""
            com = "; ".join(r.warnings) if r.success else r.message
            grey = f" style='color:{t['label']}'" if r.extra.get("shape_undetermined") else ""
            H.append(f"<tr{grey}><td>{rich(r.name)}</td><td align='right'>{rich(r.size_text())}</td>"
                     f"<td align='right'>{rich(r.strain_text())}</td><td align='right'>{r2}</td>"
                     f"<td align='right'>{r.n}</td><td style='font-size:11px'>{rich(com)}</td></tr>")
        H.append(f"</table><p style='color:{t['label']};font-size:11px'>Per-reflection methods: mean ± SD between "
                 "reflections. Linear methods: ± standard error of the regression. Upper limits are 2σ. "
                 f"<i>K</i> = {res.settings.K:.4g}; breadths are integral breadths of the instrument-corrected Voigt profile. "
                 "Method assumptions are listed in the Report tab.</p>")
        mt = methods_text(res, with_citation=False)
        H.append("<h3>Methods text</h3>"
                 f"<p style='font-size:12px'>{rich(mt)}</p>"
                 f"<p style='font-size:12px;color:{t['body']}'>{html.escape(citation(res.version))}</p>"
                 f"<p style='color:{t['label']};font-size:11px'><b>Edit ▸ Copy methods text</b> (Ctrl+Shift+C) copies the "
                 "paragraph and the citation. It describes this analysis as run; edit it to suit your Methods "
                 "section, but keep the version and DOI.</p>")
        self.txt_result.setHtml("".join(H))


def _mark_running():
    """The installed application holds a named mutex, by which the installer knows that a copy is still open."""
    if sys.platform != "win32" or not getattr(sys, "frozen", False):
        return
    create = ctypes.windll.kernel32.CreateMutexW
    create.restype = ctypes.c_void_p
    create(None, False, "LongstoneIsRunning")


def main():
    warnings.filterwarnings("ignore", category=UserWarning, module="uncertainties")
    app = QApplication.instance() or QApplication(sys.argv)
    app.setApplicationName("Longstone")
    app.setOrganizationName("UniversityOfSheffield")
    icon = os.path.join(os.path.dirname(os.path.abspath(__file__)), "longstone.ico")
    if os.path.isfile(icon):
        app.setWindowIcon(QIcon(icon))
    if sys.platform == "win32":   # own taskbar icon rather than Python's
        try:
            ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID("Sheffield.Longstone.1")
        except Exception:
            pass
    _mark_running()
    if getattr(sys, "frozen", False):
        updates.tidy()
    w = MainWindow()
    w.show()
    code = app.exec()
    if w.installer:                     # it waits for the mutex, which Windows frees as this process ends
        try:
            updates.start_installer(w.installer)
        except OSError as e:            # blocked by Windows or an administrator
            QMessageBox.warning(None, "Longstone", f"The installer could not be started ({e}). It is here:\n"
                                f"{w.installer}\n\nLongstone {__version__} is unchanged.")
    return code


if __name__ == "__main__":
    sys.exit(main())
