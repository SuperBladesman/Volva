"""File > Save current figure: whose column width, which format."""

from __future__ import annotations

from PySide6.QtWidgets import QCheckBox, QComboBox, QDialog, QDialogButtonBox, QFormLayout, QLabel

from ..figures import FORMATS, SPECS


class FigureDialog(QDialog):
    def __init__(self, view: str, journal: str, parent=None):
        super().__init__(parent)
        self.setWindowTitle(f"Save figure: {view}")
        f = QFormLayout(self)
        self.cmb_journal = QComboBox()
        for key, s in SPECS.items():
            self.cmb_journal.addItem(s.name, key)
        self.cmb_journal.setCurrentIndex(list(SPECS).index(journal))
        self.cmb_journal.currentIndexChanged.connect(self._describe)
        f.addRow("Publisher:", self.cmb_journal)
        self.cmb_width = QComboBox()
        self.widths = ["double"] if view in ("Instrument", "Gallery", "Faults") else ["single", "double"]
        for w in self.widths:
            self.cmb_width.addItem("", w)
        one = {"Monshi", "Williamson-Hall", "Voigt W-H", "Halder-Wagner", "Size by reflection", "Peak"}
        self.cmb_width.setCurrentIndex(0 if view in one else len(self.widths) - 1)
        f.addRow("Width:", self.cmb_width)
        self.cmb_format = QComboBox()
        for key, text in FORMATS.items():
            self.cmb_format.addItem(text, key)
        f.addRow("Format:", self.cmb_format)
        self.chk_zoom = QCheckBox("Keep the zoom on screen")
        self.chk_zoom.setChecked(True)
        f.addRow("", self.chk_zoom)
        self.lbl = QLabel()
        self.lbl.setObjectName("muted")
        self.lbl.setWordWrap(True)
        f.addRow(self.lbl)
        b = QDialogButtonBox(QDialogButtonBox.Save | QDialogButtonBox.Cancel)
        b.accepted.connect(self.accept)
        b.rejected.connect(self.reject)
        f.addRow(b)
        self.setMinimumWidth(460)
        self._describe()

    def _describe(self):
        s = SPECS[self.journal()]
        names = {"single": f"Single column ({s.single_mm:g} mm)", "double": f"Full page ({s.double_mm:g} mm)"}
        for i, w in enumerate(self.widths):
            self.cmb_width.setItemText(i, names[w])
        pt = f"{s.text_pt:g}" if s.text_pt == s.label_pt else f"{s.text_pt:g} to {s.label_pt:g}"
        self.lbl.setText(f"Text is {pt} pt at this width, in Arial, without gridlines or "
                         "boxes of results. Put the results in the legend: File ▸ Export results writes a draft of it, and the "
                         "numbers plotted. Check the journal's own guide as well.")

    def journal(self):
        return self.cmb_journal.currentData()

    def width(self):
        return self.cmb_width.currentData()

    def format(self):
        return self.cmb_format.currentData()

    def keep_zoom(self):
        return self.chk_zoom.isChecked()
