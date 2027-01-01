"""
Panels of the 4.2 desktop app: step cards, the phases dialog and the results dashboard.
"""

from __future__ import annotations

import html
import json
import os
import re
from typing import List, Optional

import numpy as np
from PySide6.QtCore import QSize, Qt, QUrl, Signal
from PySide6.QtGui import QImage, QPalette, QTextDocument
from PySide6.QtWidgets import (QApplication, QButtonGroup, QComboBox, QDialog, QDialogButtonBox, QDoubleSpinBox,
                               QFileDialog, QFrame, QGridLayout, QHBoxLayout, QHeaderView, QLabel, QLineEdit,
                               QListWidget, QListWidgetItem, QPushButton, QRadioButton, QScrollArea, QSizePolicy,
                               QStyle, QStyledItemDelegate, QStyleOptionComboBox, QStyleOptionHeader,
                               QStyleOptionViewItem, QStylePainter, QTableWidget, QTableWidgetItem, QTextBrowser,
                               QVBoxLayout, QWidget)

from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.figure import Figure

from .. import constants as C

from .. import plots
from ..cif import CifError, phase_from_spec
from ..typeset import hm, rich
from ..wording import count
from ..faults import CONTROL_TEXT, projection_text, unaffected_text
from ..stacking import stacking_kind
from .theme import THEMES, chip_style


# ------------------------------------------------------------------ small pieces
def label(text: str, obj: str = "", wrap: bool = True) -> QLabel:
    lb = QLabel(text)
    if obj:
        lb.setObjectName(obj)
    lb.setWordWrap(wrap)
    lb.setTextFormat(Qt.RichText)
    return lb


def soft(text: str) -> str:
    """Text with zero-width spaces after path and name separators and inside long unbroken runs, so that
    a label can wrap a long file or phase name instead of widening the window."""
    import re
    t = re.sub(r"([_\-./\\])", "\\1\u200b", str(text))
    return re.sub(r"([^\s\u200b]{24})(?=[^\s\u200b])", "\\1\u200b", t)


_FAULT_CHIP = {"faulted": "Faulted", "not separated": "Not separated", "not explained": "Not explained",
               "beyond range": "Beyond range", "no faulting": "No faulting"}


def short_verdict(res) -> str:
    """A few words for the verdict chip: the stacking verdict's own label, else the verdict's opening words."""
    st = getattr(res, "stacking", None)
    fr = st.faults if st is not None else None
    key = getattr(fr, "verdict_key", "") if fr is not None else ""
    if key in _FAULT_CHIP:
        return _FAULT_CHIP[key]
    v = (res.interpretation.verdict if res is not None and res.interpretation else "") or ""
    head = v.split(":")[0].split(";")[0].strip()
    if len(head) <= 28:
        return head
    out = ""
    for word in head.split():
        if len(out) + len(word) + 1 > 26:
            break
        out = f"{out} {word}".strip()
    return out + "…"


def verdict_tip(res) -> str:
    """The verdict's full wording for the chip's tooltip; with no faulting resolved, both verdicts."""
    it = res.interpretation
    st = getattr(res, "stacking", None)
    fr = st.faults if st is not None else None
    fv = getattr(fr, "verdict", "") if fr is not None else ""
    return f"{fv}. {it.verdict}" if fv and fv != it.verdict else it.verdict


class RichDelegate(QStyledItemDelegate):
    """Draws an item's text as rich text, so that a table or list cell can carry subscripts (#74). The item's
    text is plain analysis text, set by rich() here; an item whose text starts with '<' is taken as HTML."""

    def _doc(self, option, index):
        doc = QTextDocument()
        doc.setDefaultFont(option.font)
        text = str(index.data() or "")
        html_text = text if text.startswith("<") else rich(text)
        col = option.palette.color(QPalette.HighlightedText if option.state & QStyle.State_Selected
                                   else QPalette.Text).name()
        doc.setHtml(f"<span style='color:{col}'>{html_text}</span>")
        doc.setDocumentMargin(2)
        return doc

    def paint(self, painter, option, index):
        opt = QStyleOptionViewItem(option)
        self.initStyleOption(opt, index)
        opt.text = ""
        style = opt.widget.style() if opt.widget else QApplication.style()
        style.drawControl(QStyle.CE_ItemViewItem, opt, painter, opt.widget)
        doc = self._doc(opt, index)
        painter.save()
        r = style.subElementRect(QStyle.SE_ItemViewItemText, opt, opt.widget)
        painter.translate(r.left(), r.top() + max(0, (r.height() - doc.size().height()) / 2))
        doc.drawContents(painter)
        painter.restore()

    def sizeHint(self, option, index):
        doc = self._doc(option, index)
        return QSize(int(doc.idealWidth()) + 8, int(doc.size().height()) + 2)


GUIDE_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "guide")


class GuideBrowser(QTextBrowser):
    """A QTextBrowser that scales the guide's images itself, smoothly and for the screen's pixel density.
    The images are drawn at twice the size they are shown (figures no wider than FIG_MAX_W), so on a
    high-density screen they are sharp, and on an ordinary one they are reduced without aliasing."""

    FIG_MAX_W = 540

    def loadResource(self, kind, url):
        if kind == QTextDocument.ImageResource:
            path = url.toLocalFile() or os.path.join(GUIDE_DIR, url.path())
            img = QImage(path)
            if not img.isNull():
                shown = img.width() / 2
                if "/fig/" in path.replace("\\", "/"):
                    shown = min(self.FIG_MAX_W, shown)
                dpr = self.devicePixelRatioF() or 1.0
                w = max(1, round(shown * dpr))
                out = img.scaledToWidth(w, Qt.SmoothTransformation)
                out.setDevicePixelRatio(dpr)
                return out
        return super().loadResource(kind, url)


class GuidePane(QWidget):
    """The Longstone guide (#77): the pages of docs/guide, built into longstone/guide, shown beside the results.
    The page is white, like the plots, so that the equations (drawn dark) read in either theme."""

    def __init__(self, parent=None):
        super().__init__(parent)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(6, 6, 6, 6)
        bar = QHBoxLayout()
        self.btn_back = QPushButton("◀")
        self.btn_back.setToolTip("Back")
        self.btn_back.setAccessibleName("Back")
        self.btn_fwd = QPushButton("▶")
        self.btn_fwd.setToolTip("Forward")
        self.btn_fwd.setAccessibleName("Forward")
        btn_home = QPushButton("Contents")
        for b in (self.btn_back, self.btn_fwd, btn_home):
            bar.addWidget(b)
        bar.addStretch()
        lay.addLayout(bar)
        self.view = GuideBrowser()
        self.view.setObjectName("guide")
        self.view.setOpenExternalLinks(True)
        self.view.setStyleSheet("QTextBrowser#guide { background: #FFFFFF; color: #0D1925; border: none; }")
        self.view.setSearchPaths([GUIDE_DIR])
        lay.addWidget(self.view, 1)
        self.btn_back.clicked.connect(self.view.backward)
        self.btn_fwd.clicked.connect(self.view.forward)
        btn_home.clicked.connect(lambda: self.open("contents"))
        self.view.backwardAvailable.connect(self.btn_back.setEnabled)
        self.view.forwardAvailable.connect(self.btn_fwd.setEnabled)
        self.btn_back.setEnabled(False)
        self.btn_fwd.setEnabled(False)
        try:
            with open(os.path.join(GUIDE_DIR, "anchors.json"), encoding="utf-8") as f:
                self.anchors = json.load(f)
        except OSError:
            self.anchors = {}

    def available(self) -> bool:
        return bool(self.anchors)

    def open(self, anchor: str = "contents"):
        """Show the page that holds anchor, scrolled to it; the contents page if the anchor is unknown."""
        page = self.anchors.get(anchor) or self.anchors.get("contents")
        if page is None:
            self.view.setHtml("<p>The guide is not installed with this copy of Longstone. It is in docs/guide on "
                              "<a href='https://github.com/SuperBladesman/Longstone/tree/main/docs/guide'>GitHub</a>.</p>")
            return
        url = QUrl.fromLocalFile(os.path.join(GUIDE_DIR, page))
        if anchor in self.anchors:
            url.setFragment(anchor)
        self.view.setSource(url)

    def source_anchor(self) -> str:
        return self.view.source().fragment()


class RichCombo(QComboBox):
    """A combo box that shows its items as rich text (L<sub>vol</sub>, LaB<sub>6</sub>, Cu Kα) while keeping the
    plain item text as its value, which settings, files and scripts use (#74)."""

    def __init__(self, display=rich, parent=None):
        super().__init__(parent)
        self._display = display
        self.setItemDelegate(_ComboDelegate(display, self))

    def paintEvent(self, _):
        p = QStylePainter(self)
        opt = QStyleOptionComboBox()
        self.initStyleOption(opt)
        text = opt.currentText
        opt.currentText = ""
        p.drawComplexControl(QStyle.CC_ComboBox, opt)
        p.drawControl(QStyle.CE_ComboBoxLabel, opt)
        r = self.style().subControlRect(QStyle.CC_ComboBox, opt, QStyle.SC_ComboBoxEditField, self)
        doc = QTextDocument()
        doc.setDefaultFont(self.font())
        doc.setDocumentMargin(0)
        role = QPalette.Text if self.isEnabled() else QPalette.PlaceholderText
        doc.setHtml(f"<span style='color:{self.palette().color(role).name()}'>{self._display(text)}</span>")
        p.save()
        p.setClipRect(r)
        p.translate(r.left() + 4, r.top() + max(0, (r.height() - doc.size().height()) / 2))
        doc.drawContents(p)
        p.restore()


class _ComboDelegate(RichDelegate):
    def __init__(self, display, parent=None):
        super().__init__(parent)
        self._display_fn = display

    def _doc(self, option, index):
        doc = QTextDocument()
        doc.setDefaultFont(option.font)
        col = option.palette.color(QPalette.HighlightedText if option.state & QStyle.State_Selected
                                   else QPalette.Text).name()
        doc.setHtml(f"<span style='color:{col}'>{self._display_fn(str(index.data() or ''))}</span>")
        doc.setDocumentMargin(4)
        return doc


def radiation_text(name: str) -> str:
    """'Cu Ka', as the settings store it, shown as Cu Kα."""
    return rich(re.sub(r"\bKa\b", "Kα", str(name)))


class RichHeader(QHeaderView):
    """A horizontal header whose labels are drawn as rich text (β / β<sub>inst</sub>)."""

    def __init__(self, parent=None):
        super().__init__(Qt.Horizontal, parent)

    def paintSection(self, painter, rect, index):
        if not rect.isValid():
            return
        opt = QStyleOptionHeader()
        self.initStyleOption(opt)
        opt.rect = rect
        opt.section = index
        text = str(self.model().headerData(index, Qt.Horizontal, Qt.DisplayRole) or "")
        opt.text = ""
        painter.save()
        self.style().drawControl(QStyle.CE_Header, opt, painter, self)
        doc = QTextDocument()
        doc.setDefaultFont(self.font())
        doc.setDocumentMargin(0)
        col = self.palette().color(QPalette.ButtonText).name()
        doc.setHtml(f"<span style='color:{col}'>{rich(text)}</span>")
        painter.translate(rect.left() + max(4, (rect.width() - doc.idealWidth()) / 2),
                          rect.top() + max(0, (rect.height() - doc.size().height()) / 2))
        doc.drawContents(painter)
        painter.restore()

    def sectionSizeFromContents(self, index):
        sz = super().sectionSizeFromContents(index)
        doc = QTextDocument()
        doc.setDefaultFont(self.font())
        doc.setHtml(rich(str(self.model().headerData(index, Qt.Horizontal, Qt.DisplayRole) or "")))
        return QSize(max(sz.width(), int(doc.idealWidth()) + 16), sz.height())


class ElidedLabel(QLabel):
    """A one-line label that shortens its text in the middle to fit, with the whole text as its tooltip."""

    def __init__(self, text: str = "", obj: str = "", parent=None):
        super().__init__(parent)
        if obj:
            self.setObjectName(obj)
        self.setTextFormat(Qt.PlainText)
        self.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)
        self._full = ""
        self.setText(text)

    def setText(self, text):
        self._full = str(text)
        self.setToolTip(self._full)
        self._elide()

    def text(self):
        return self._full

    def resizeEvent(self, e):
        super().resizeEvent(e)
        self._elide()

    def _elide(self):
        QLabel.setText(self, self.fontMetrics().elidedText(self._full, Qt.ElideMiddle, max(self.width(), 60)))


class StepCard(QFrame):
    """A numbered step of the workflow rail: title, status dot and content."""

    def __init__(self, number: int, title: str, parent=None):
        super().__init__(parent)
        self.setObjectName("card")
        self._lay = QVBoxLayout(self)
        self._lay.setContentsMargins(14, 12, 14, 12)
        self._lay.setSpacing(6)
        head = QHBoxLayout()
        no = QLabel(str(number))
        no.setObjectName("stepno")
        no.setAlignment(Qt.AlignCenter)
        head.addWidget(no)
        t = QLabel(title)
        t.setObjectName("h2")
        head.addWidget(t, 1)
        self.status = QLabel("")
        self.status.setObjectName("muted")
        head.addWidget(self.status)
        self._lay.addLayout(head)
        self.set_status("", ok=None)

    def set_status(self, text: str, ok: Optional[bool] = True, theme: str = "dark"):
        t = THEMES[theme]
        col = t["pass_bg"] if ok else (t["flag_bg"] if ok is False else t["divider"])
        self.status.setText(f"<span style='color:{col}'>●</span> {html.escape(text)}" if text else "")

    def add(self, w):
        if isinstance(w, QWidget):
            self._lay.addWidget(w)
        else:
            self._lay.addLayout(w)
        return w


# ------------------------------------------------------------------ phases dialog
class PhasesDialog(QDialog):
    """Phases (CIF or cell and space group), excluded ranges and the opt-in stacking analysis."""

    def __init__(self, phases: List[dict], ranges: List[list], reasons: List[str], stacking: str, breadth: str,
                 start_dir: str = "", parent=None):
        super().__init__(parent)
        self.setWindowTitle("Phases, stacking and excluded ranges")
        self.resize(1080, 760)
        self.setAcceptDrops(True)
        self.start_dir = start_dir
        self.phases = [dict(p) for p in phases]
        root = QHBoxLayout(self)
        root.setSpacing(14)

        # ---- phases
        left = QFrame()
        left.setObjectName("card")
        lv = QVBoxLayout(left)
        lv.addWidget(label("Phases", "h2"))
        lv.addWidget(label("The first phase is the one analysed; the others only label peaks. Leave out a phase "
                           "that is not in the sample: every line of every phase counts.", "muted"))
        drop = QFrame()
        drop.setObjectName("banner")
        dl = QVBoxLayout(drop)
        dl.addWidget(label("<b>Drop CIF files here</b>, or", wrap=False), 0, Qt.AlignHCenter)
        b = QPushButton("Choose CIF files…")
        b.clicked.connect(self._choose)
        dl.addWidget(b, 0, Qt.AlignHCenter)
        lv.addWidget(drop)
        self.alert = label("", "muted")
        self._refused = None             # a CIF refused for its cell, offered in the form (#74)
        self.alert_box = QFrame()
        self.alert_box.setObjectName("alert")
        al = QVBoxLayout(self.alert_box)
        al.addWidget(self.alert)
        self.alert_box.setVisible(False)
        lv.addWidget(self.alert_box)
        self.empty = label("No phase yet, so the peaks are not indexed. Add the phase's CIF above, or enter its "
                           "cell and space group below.", "muted")
        lv.addWidget(self.empty)
        self.list = QListWidget()
        self.list.setMinimumHeight(72)
        self.list.setMaximumHeight(180)
        self.list.setItemDelegate(RichDelegate(self.list))
        lv.addWidget(self.list)
        self.list_buttons = QWidget()
        row = QHBoxLayout(self.list_buttons)
        row.setContentsMargins(0, 0, 0, 0)
        for text, fn in (("Make first (analysed)", self._first), ("Remove", self._remove)):
            bb = QPushButton(text)
            bb.clicked.connect(fn)
            row.addWidget(bb)
        row.addStretch()
        lv.addWidget(self.list_buttons)
        # a second way in, folded away: a phase from its cell and space group, without a CIF
        self.btn_cell = QPushButton("Or enter a cell and space group  ▸")
        self.btn_cell.setCheckable(True)
        self.btn_cell.setObjectName("link")
        self.btn_cell.toggled.connect(self._show_cell_form)
        lv.addWidget(self.btn_cell, 0, Qt.AlignLeft)
        self.cell_form = QWidget()
        cf = QVBoxLayout(self.cell_form)
        cf.setContentsMargins(0, 0, 0, 0)
        g = QGridLayout()
        self.cell = []
        for i, (name, val) in enumerate(zip(("a / Å", "b / Å", "c / Å", "α / °", "β / °", "γ / °"),
                                            (3.0, 3.0, 5.0, 90.0, 90.0, 120.0))):
            sp = QDoubleSpinBox(decimals=5, minimum=0.5, maximum=200.0, value=val)
            if i >= 3:
                sp.setRange(10.0, 170.0)
                sp.setDecimals(3)
            g.addWidget(QLabel(name), 0, i)
            g.addWidget(sp, 1, i)
            self.cell.append(sp)
        cf.addLayout(g)
        r2 = QHBoxLayout()
        self.ed_sg = QLineEdit()
        self.ed_sg.setPlaceholderText("Space group, e.g. P 63 m c or 186")
        self.ed_name = QLineEdit()
        self.ed_name.setPlaceholderText("Name")
        badd = QPushButton("Add phase")
        badd.clicked.connect(self._add_cell)
        r2.addWidget(self.ed_sg, 2)
        r2.addWidget(self.ed_name, 1)
        r2.addWidget(badd)
        cf.addLayout(r2)
        self.cell_form.setVisible(False)
        lv.addWidget(self.cell_form)
        lv.addStretch()
        root.addWidget(left, 3)

        # ---- stacking and ranges
        right = QVBoxLayout()
        st = QFrame()
        st.setObjectName("card")
        sv = QVBoxLayout(st)
        sv.addWidget(label("Stacking faults", "h2"))
        self.suggest = QFrame()
        self.suggest.setObjectName("banner")
        sl = QVBoxLayout(self.suggest)
        self.suggest_text = label("")
        sl.addWidget(self.suggest_text)
        sv.addWidget(self.suggest)
        self.grp = QButtonGroup(self)
        self.radios = {}
        for key, text in (("none", "Off"), ("auto", "From the space group"),
                          ("abc", "ABC stacking (P3, O3), set by hand"),
                          ("two-layer", "Two-layer stacking (P2, hcp, wurtzite), set by hand")):
            rb = QRadioButton(text)
            self.grp.addButton(rb)
            self.radios[key] = rb
            sv.addWidget(rb)
        self.radios.get(stacking, self.radios["none"]).setChecked(True)
        sv.addWidget(QLabel("Breadths fitted"))
        self.cmb_breadth = QComboBox()
        self.cmb_breadth.addItems(["total", "lorentzian", "auto"])
        self.cmb_breadth.setItemText(0, "total")
        self.cmb_breadth.setCurrentText(breadth)
        self.cmb_breadth.setToolTip("total: total sample breadths (recommended); lorentzian: Lorentzian parts only; "
                                    "auto: total unless the main analysis resolved a strain")
        sv.addWidget(self.cmb_breadth)
        sv.addWidget(label("The size model, the strain term and the joint fault and cross-strain fit are chosen by "
                           "the data; the report says which were used and why.", "muted"))
        right.addWidget(st)

        ex = QFrame()
        ex.setObjectName("card")
        ev = QVBoxLayout(ex)
        eh = QHBoxLayout()
        eh.addWidget(label("Excluded ranges", "h2"), 1)
        b1 = QPushButton("Add range")
        b1.clicked.connect(lambda: self._add_range(10.0, 12.0, ""))
        b2 = QPushButton("Remove")
        b2.clicked.connect(self._remove_range)
        eh.addWidget(b1)
        eh.addWidget(b2)
        ev.addLayout(eh)
        self.ranges = QTableWidget(0, 3)
        self.ranges.setHorizontalHeaderLabels(["From 2θ / °", "To 2θ / °", "Reason"])
        self.ranges.verticalHeader().setVisible(False)
        self.ranges.horizontalHeader().setStretchLastSection(True)
        ev.addWidget(self.ranges)
        ev.addWidget(label("Peaks inside a range are fitted but not used; the methods text gives each range with "
                           "its reason.", "muted"))
        right.addWidget(ex, 1)
        bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        bb.button(QDialogButtonBox.Ok).setText("Apply")
        bb.button(QDialogButtonBox.Ok).setObjectName("primary")
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        right.addWidget(bb)
        root.addLayout(right, 2)

        for i, r in enumerate(ranges):
            self._add_range(r[0], r[1], reasons[i] if i < len(reasons) else "")
        self._refresh()

    # ---- phases
    def _describe(self, spec) -> str:
        """One line of HTML for the list: name, space group typeset, cell and source."""
        ph = phase_from_spec(spec)
        a, b, c, al, be, ga = ph.cell
        src = (os.path.basename(spec["cif"]) + (", cell entered by hand" if spec.get("cell") else "")
               if spec.get("cif") else "cell and space group")
        return (f"{html.escape(ph.name)}  ·  {hm(ph.space_group)}  ·  <i>a</i> {a:.4f}, <i>b</i> {b:.4f}, "
                f"<i>c</i> {c:.4f} Å; α {al:g}, β {be:g}, γ {ga:g}°  ·  {html.escape(src)}"
                + (f"  ·  {count(len(ph.notes), 'note')}" if ph.notes else ""))

    def _show_cell_form(self, on):
        self.cell_form.setVisible(on)
        self.btn_cell.setText("Or enter a cell and space group  " + ("▾" if on else "▸"))

    def _try_add(self, spec):
        try:
            self._describe(spec)
        except (CifError, Exception) as e:   # refused, with the reason
            name = os.path.basename(spec.get("cif", "")) or spec.get("name", "phase")
            if isinstance(e, CifError) and e.cell is not None and spec.get("cif") and not spec.get("cell"):
                # the file's cell does not fit its space group: offer both, to correct by hand
                a, b, c, al, be, ga = e.cell
                for sp, v in zip(self.cell, e.cell):
                    sp.setValue(v)
                self.ed_sg.setText(e.space_group or "")
                self.ed_name.setText(e.name or "")
                self._refused = {"cif": spec["cif"], "space_group": e.space_group}
                self.btn_cell.setChecked(True)
                msg = (f"<b>{html.escape(name)} was not added.</b> Its cell (<i>a</i> {a:g}, <i>b</i> {b:g}, "
                       f"<i>c</i> {c:g} Å; α {al:g}, β {be:g}, γ {ga:g}°) does not have the symmetry of its space "
                       f"group, {hm(e.space_group)}. The form below holds both: correct the one that is wrong, then "
                       "press <b>Add phase</b>. With the space group unchanged, the file's atoms are kept.")
            else:
                why = str(e)
                if why.startswith(name + ": "):            # the reader names the file too
                    why = why[len(name) + 2:]
                msg = f"<b>{html.escape(name)} was not added.</b> {rich(why[:1].upper() + why[1:])}"
            self.alert.setText(msg)
            self.alert_box.setVisible(True)
            return
        self.alert_box.setVisible(False)
        self.phases.append(spec)
        self._refused = None
        self.btn_cell.setChecked(False)
        self._refresh()

    def _choose(self):
        fps, _ = QFileDialog.getOpenFileNames(self, "Choose CIF files", self.start_dir, "CIF (*.cif);;All files (*)")
        for fp in fps:
            self._try_add({"cif": fp})

    def dragEnterEvent(self, e):
        if e.mimeData().hasUrls():
            e.acceptProposedAction()

    def dropEvent(self, e):
        for u in e.mimeData().urls():
            fp = u.toLocalFile()
            if fp.lower().endswith(".cif"):
                self._try_add({"cif": fp})

    def _add_cell(self):
        cell, sg = [sp.value() for sp in self.cell], self.ed_sg.text().strip()
        ref = getattr(self, "_refused", None)
        if ref and " ".join(sg.split()).lower() == " ".join(str(ref["space_group"]).split()).lower():
            # a refused CIF with its cell corrected: keep the file's atoms, so that intensities can be calculated
            spec = {"cif": ref["cif"], "cell": cell, "name": self.ed_name.text().strip() or None}
        else:
            spec = {"cell": cell, "space_group": sg, "name": self.ed_name.text().strip() or None}
        if not spec["name"]:
            spec.pop("name")
        self._try_add(spec)

    def _first(self):
        i = self.list.currentRow()
        if i > 0:
            self.phases.insert(0, self.phases.pop(i))
            self._refresh()

    def _remove(self):
        i = self.list.currentRow()
        if 0 <= i < len(self.phases):
            self.phases.pop(i)
            self._refresh()

    def _refresh(self):
        self.list.clear()
        for i, spec in enumerate(self.phases):
            try:
                text = self._describe(spec)
            except Exception as e:  # a file that was readable before but not now
                text = html.escape(f"{spec}: {e}")
            QListWidgetItem(("<b>Analysed:</b> " if i == 0 else "<span>Labels only:</span> ") + text, self.list)
        self.empty.setVisible(not self.phases)
        self.list.setVisible(bool(self.phases))
        self.list_buttons.setVisible(bool(self.phases))
        kind = None
        if self.phases:
            try:
                ph = phase_from_spec(self.phases[0])
                kind = stacking_kind(ph)
                name = f"{html.escape(ph.name)} ({hm(ph.space_group)})"
            except Exception:
                kind = None
        if kind:
            self.suggest_text.setText(f"<b>{name} can hold {kind} stacking faults.</b> The analysis is "
                                      "off unless you turn it on: the same space groups include graphite, "
                                      "MoS<sub>2</sub>, MAX phases and NiAs types, where it may not be wanted.")
        self.suggest.setVisible(bool(kind))

    # ---- ranges
    def _add_range(self, lo, hi, reason):
        r = self.ranges.rowCount()
        self.ranges.insertRow(r)
        for j, v in enumerate((f"{lo:g}", f"{hi:g}", reason)):
            self.ranges.setItem(r, j, QTableWidgetItem(v))

    def _remove_range(self):
        r = self.ranges.currentRow()
        if r >= 0:
            self.ranges.removeRow(r)

    # ---- result
    def _parse_ranges(self):
        """(ranges, reasons, rows that could not be read). A decimal comma is accepted; an empty row is skipped."""
        ranges, reasons, bad = [], [], []
        for r in range(self.ranges.rowCount()):
            cells = [self.ranges.item(r, j).text().strip() if self.ranges.item(r, j) is not None else ""
                     for j in range(3)]
            if not cells[0] and not cells[1]:
                continue
            try:
                lo, hi = (float(c.replace(",", ".")) for c in cells[:2])
            except ValueError:
                bad.append(r + 1)
                continue
            ranges.append([min(lo, hi), max(lo, hi)])
            reasons.append(cells[2])
        return ranges, reasons, bad

    def accept(self):
        _, _, bad = self._parse_ranges()
        if bad:
            self.alert.setText(f"<b>Excluded range{'s' if len(bad) > 1 else ''} in row{'s' if len(bad) > 1 else ''} "
                               f"{', '.join(map(str, bad))} could not be read.</b> Give both limits as numbers in "
                               "degrees 2θ, or remove the row.")
            self.alert_box.setVisible(True)
            return
        super().accept()

    def values(self):
        ranges, reasons, _ = self._parse_ranges()
        stacking = next(k for k, rb in self.radios.items() if rb.isChecked())
        return self.phases, ranges, reasons, stacking, self.cmb_breadth.currentText()


# ------------------------------------------------------------------ results dashboard
def key_number_tiles(res) -> list:
    """The size and strain the verdict quotes, and the spread across methods; the methods table has the rest."""
    it, lab = res.interpretation, res.settings.size_label
    tiles = []
    if np.isfinite(getattr(it, "headline_size", np.nan)) and not getattr(it, "anisotropic", False):
        err = f" ± {it.headline_size_err:.1f}" if np.isfinite(it.headline_size_err) else ""
        tiles.append((lab, f"{it.headline_size:.1f}{err} nm", (it.headline_method or "recommended method")
                      + (", lower bound" if res.profile is None else "")))
        if np.isfinite(getattr(it, "headline_strain", np.nan)):
            err = f" ± {100 * it.headline_strain_err:.3f}" if np.isfinite(it.headline_strain_err) else ""
            tiles.append(("Strain e", f"{100 * it.headline_strain:.3f}{err} %", it.headline_method))
        else:
            ul = getattr(it, "strain_upper", np.nan)
            state = {"not_resolved": "not resolved", "inconsistent": "evidence mixed",
                     "resolved": "indicated, not quantified"}.get(it.strain_state, "not assessed")
            tiles.append(("Strain e", state, f"< {100 * ul:.3f} % (2σ)" if np.isfinite(ul) and state == "not resolved"
                          else "see the Strain finding"))
        lo, hi = it.size_range
        if np.isfinite(lo) and np.isfinite(hi) and hi > lo:
            n = getattr(it, "size_range_n", 0)
            tiles.append(("Across methods", f"{lo:.1f}–{hi:.1f} nm",
                          f"{n} methods, different assumptions" if n else "different assumptions"))
        return tiles
    return tiles      # no single size quoted (not reported, anisotropic, beyond resolution): no tiles


class ResultsView(QWidget):
    """Verdict, key numbers, what decided it, the fault plot and families, then the full details."""
    open_details = Signal()

    def __init__(self, details: QTextBrowser, parent=None):
        super().__init__(parent)
        self.theme = "dark"
        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        outer.addWidget(scroll)
        body = QWidget()
        body.setObjectName("page")
        scroll.setWidget(body)
        self.v = QVBoxLayout(body)
        self.v.setContentsMargins(12, 12, 12, 12)
        self.v.setSpacing(12)

        self.tiles = QGridLayout()
        self.tiles.setSpacing(10)
        self.v.addLayout(self.tiles)

        mid = QHBoxLayout()
        self.plot_card = QFrame()
        self.plot_card.setObjectName("card")
        pl = QVBoxLayout(self.plot_card)
        self.fig = Figure(figsize=(6.4, 4.2), dpi=100, facecolor="white")
        self.canvas = FigureCanvasQTAgg(self.fig)
        self.canvas.setMinimumHeight(340)
        pl.addWidget(self.canvas)
        mid.addWidget(self.plot_card, 3)
        self.tests_card = QFrame()
        self.tests_card.setObjectName("card")
        tl = QVBoxLayout(self.tests_card)
        tl.addWidget(label("What decided it", "h2"))
        self.tests = label("")
        self.tests.setAlignment(Qt.AlignTop)
        tl.addWidget(self.tests, 1)
        mid.addWidget(self.tests_card, 2)
        self.v.addLayout(mid)

        self.fam_card = QFrame()
        self.fam_card.setObjectName("card")
        fl = QVBoxLayout(self.fam_card)
        fl.addWidget(label("Reflection families", "h2"))
        self.fam = QTableWidget(0, 5)
        self.fam.setHorizontalHeaderLabels(["Family", "Lines", "Family fit", "Williamson–Hall within the family",
                                            "Role"])
        self.fam.setItemDelegate(RichDelegate(self.fam))
        self.fam.verticalHeader().setVisible(False)
        self.fam.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents)
        self.fam.horizontalHeader().setStretchLastSection(True)
        fl.addWidget(self.fam)
        self.v.addWidget(self.fam_card)

        dcard = QFrame()
        dcard.setObjectName("card")
        dl = QVBoxLayout(dcard)
        self.details_title = label("Getting started", "h2")
        dl.addWidget(self.details_title)
        self.details = details
        details.setMinimumHeight(200)
        dl.addWidget(details)
        self.v.addWidget(dcard)

    def _tile(self, title, value, sub, r, c):
        f = QFrame()
        f.setObjectName("card")
        f.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Preferred)
        lay = QVBoxLayout(f)
        lay.setSpacing(2)
        lay.addWidget(label(rich(title), "tilelabel"))
        val = label(rich(value), "tilevalue")
        val.setTextInteractionFlags(Qt.TextSelectableByMouse)
        lay.addWidget(val)
        lay.addWidget(label(rich(sub), "muted"))
        self.tiles.addWidget(f, r, c)

    def _clear_tiles(self):
        while self.tiles.count():
            w = self.tiles.takeAt(0).widget()
            if w is not None:
                w.hide()
                w.setParent(None)
                w.deleteLater()

    def show_result(self, res, theme: str = "dark"):
        self.theme = theme
        t = THEMES[theme]
        self._clear_tiles()
        if res is None or res.interpretation is None:
            self.details_title.setText("Getting started")
            self.details.setMinimumHeight(200)
            for w in (self.plot_card, self.tests_card, self.fam_card):
                w.setVisible(False)
            return
        self.details.setMinimumHeight(640)
        self.details_title.setText("Details: findings, the six methods and the Methods text")
        # the verdict and headline sit in the strip above the tabs; this page starts with the numbers
        it = res.interpretation
        st = getattr(res, "stacking", None)
        fr = st.faults if st is not None else None

        tiles = []
        if st is not None and st.fit_ok and it.verdict_level != "critical":
            lab = res.settings.size_label
            tiles.append((f"{lab} along c", f"{st.L_c:.1f} ± {st.L_c_err:.1f} nm", f"{st.shape} size model"))
            if not st.isotropic:
                tiles.append((f"{lab} in-plane", f"{st.L_ab:.1f} ± {st.L_ab_err:.1f} nm",
                              "cylinder D = %.1f nm" % st.cylinder_D if st.cylinder_D else "unaffected hk0 lines"))
            if fr is not None and np.isfinite(fr.Lambda_c):
                tiles.append(("Stacking coherence Λ_c", f"{fr.Lambda_c:.1f} ± {fr.Lambda_c_err:.1f} nm",
                              "1 / B_rod, any fault model"))
            names = {"twin": "Twins", "inversion": "Isolated inversions", "persistent": "Growth faults (persistent)",
                     "isolated": "Deformation faults (isolated)"}
            for p in (fr.probabilities if fr is not None else []):
                if np.isfinite(p.value):
                    tiles.append((names.get(p.model, p.model), f"{p.value:.4f} ± {p.err:.4f}",
                                  p.method + ("" if p.in_range else ", out of range")))
            if st.strain_in_fit:
                tiles.append(("Strain e (isotropic)", f"{50 * st.strain_S:.3f} ± {50 * st.strain_S_err:.3f} %",
                              f"kept by F-test, p = {st.strain_p:.2g}"))
        else:
            tiles = key_number_tiles(res)
        for i, (a, b, c) in enumerate(tiles):
            self._tile(a, b, c, i // 3, i % 3)

        has_st = st is not None and fr is not None and getattr(fr, "assessed", False)
        for w in (self.plot_card, self.tests_card, self.fam_card):
            w.setVisible(has_st)
        if not has_st:
            return
        try:
            plots.plot_faults(self.fig, res, single=True)
        except Exception as e:  # never let a plot crash the app
            plots._empty(self.fig, f"Plot error: {e}")
        self.canvas.draw_idle()

        def row(ok, title, detail):
            col = t["pass_bg"] if ok else t["flag_bg"]
            mark = "✓" if ok else "!"
            return (f"<tr><td valign='top' style='padding:4px 8px 4px 0'><span style='background:{col};"
                    f"color:{t['pass_fg'] if ok else t['flag_fg']};padding:1px 6px;border-radius:4px'>{mark}</span></td>"
                    f"<td style='padding:4px 0'><span style='color:{t['text']}'>{rich(title)}</span><br>"
                    f"<span style='color:{t['label']};font-size:11px'>{rich(detail)}</span></td></tr>")
        rows = []
        pj, un = fr.projection, fr.unaffected
        if pj.get("tested"):
            rows.append(row(pj["passed"], projection_text(fr),
                            f"χ² {pj['chi2']:.1f} for {pj['dof']} d.o.f., p = {pj['p']:.2g}"))
        if un.get("tested"):
            rows.append(row(un["passed"], unaffected_text(fr),
                            f"χ² {un['chi2']:.2f} for {un['dof']} d.o.f., p = {un['p']:.2g}"))
        cs = fr.control.get("status")
        ctext = CONTROL_TEXT.get(cs, str(cs))
        detail = " · ".join(f"{a} {b:+.1f}σ" for a, b in fr.control.get("lines", [])) or fr.control.get("note", "")
        rows.append(row(cs == "agree", ctext, detail))
        if fr.joint.get("tested"):
            rows.append(row(bool(fr.joint.get("separates")),
                            "Joint fit separates faults from cross strain" if fr.joint.get("separates")
                            else "Joint fit cannot separate faults from cross strain",
                            f"Δχ² = {fr.joint.get('delta_chi2', float('nan')):.1f}, p = {fr.joint.get('p', float('nan')):.2g}; s = "
                            f"{1000 * fr.joint['cross_strain_per_nm']:.1f} ± {1000 * fr.joint['cross_strain_err']:.1f}"
                            " × 10⁻³" + (f"; {fr.joint['note']}" if fr.joint.get("note") else "")))
        if fr.parity:
            rows.append(row(fr.parity.get("status") != "reversed", f"Parity test: {fr.parity.get('status')}",
                            f"slopes {1000 * fr.parity.get('b_even', np.nan):.1f} and "
                            f"{1000 * fr.parity.get('b_odd', np.nan):.1f} × 10⁻³ nm⁻¹" if "b_even" in fr.parity
                            else fr.parity.get("note", "")))
        if fr.shift:
            rows.append(row(True, f"Shift test: {fr.shift.get('status')}", fr.shift.get("note", "")))
        if st.model == "ABC" and np.isfinite(fr.B_rod):
            db = st.layer_nm * fr.B_rod
            rows.append(row(not fr.below_floor, "Fault term above the detection limit" if not fr.below_floor
                            else "Fault term below the detection limit",
                            f"d B_rod = {db:.4f}; limit {C.FAULT_DETECTION_DB_ABC:g}, from unfaulted synthetic powders"))
        for h in fr.handover:
            rows.append(row(False, "Hand over to a full fault refinement", h))
        for c in getattr(fr, "cautions", []):
            rows.append(row(False, "Caution", c[0].upper() + c[1:] + "."))
        self.tests.setText("<table>" + "".join(rows) + "</table>")

        self.fam.setRowCount(0)
        for f in st.families:
            r = self.fam.rowCount()
            self.fam.insertRow(r)
            for j, v in enumerate((f.family, ", ".join(f.lines), st.family_fit_text(f), f.wh_text,
                                   st.family_role(f))):
                self.fam.setItem(r, j, QTableWidgetItem(v))
        self.fam.resizeRowsToContents()
        h = self.fam.horizontalHeader().height() + 2 * self.fam.frameWidth() + 2
        h += sum(self.fam.rowHeight(i) for i in range(self.fam.rowCount()))
        if self.fam.horizontalScrollBar().isVisible():
            h += self.fam.horizontalScrollBar().height()
        self.fam.setFixedHeight(h)        # every family visible, no scroll bar inside the page
