"""
Colours and the Qt style sheet for the desktop app (4.2).

The app chrome uses tokens of Crameri's Scientific colour maps: dark blue by default, with five others under
View > Colour scheme; plots stay on white in the white-safe batlowS colours (longstone/plots.py), so that figures
export as they are seen. Text colours reach 4.5:1 against their backgrounds.

Crameri, F. (2018). Scientific colour maps. Zenodo. https://doi.org/10.5281/zenodo.1243862
Crameri, F., Shephard, G. E. & Heron, P. J. (2020). The misuse of colour in science communication.
Nature Communications 11, 5444. https://doi.org/10.1038/s41467-020-19160-7
"""

from __future__ import annotations

import os
import tempfile

DARK = dict(
    page="#0D1925", band="#0F2236", card="#0F2236", rule="#1A446D", divider="#122D48",
    text="#ECEDEE", body="#C5C9D2", label="#A3B1CA", quiet="#7494C9",
    accent="#F29D6D", accent_hover="#FDAFA7", on_accent="#011959", input="#0D1925", selection="#1A446D",
    pass_bg="#185562", pass_fg="#ECEDEE", flag_bg="#B38E2F", flag_fg="#011959", fail_bg="#7C1B06", fail_fg="#ECEDEE",
    info_bg="#12304D",
)
LIGHT = dict(
    page="#F4F5F7", band="#FFFFFF", card="#FFFFFF", rule="#B8C3D6", divider="#D1D3D9",
    text="#0D1925", body="#1F2A3A", label="#3B4F6B", quiet="#3B6BAB",
    accent="#BE541A", accent_hover="#A8480F", on_accent="#FFFFFF", input="#FFFFFF", selection="#D6E2F3",
    pass_bg="#185562", pass_fg="#FFFFFF", flag_bg="#B38E2F", flag_fg="#011959", fail_bg="#7C1B06", fail_fg="#FFFFFF",
    info_bg="#E6EEF8",
)
# Further schemes, each built on one of Crameri's maps. Backgrounds follow the map's own dark or pale end.
CREAM = dict(                                   # lajolla, pale end: softer than white, for long reading
    page="#FBF6E6", band="#F4ECD3", card="#FFFBEF", rule="#CDBB91", divider="#E3D8B8",
    text="#241D06", body="#3F2615", label="#5E4A2E", quiet="#7D3B35",
    accent="#A33F31", accent_hover="#7D3B35", on_accent="#FFFFFF", input="#FFFDF5", selection="#F3DFA9",
    pass_bg="#185562", pass_fg="#FFFFFF", flag_bg="#B38E2F", flag_fg="#011959", fail_bg="#7C1B06", fail_fg="#FFFFFF",
    info_bg="#F7E9C2",
)
PLUM = dict(                                    # tokyo, dark end
    page="#1C0E34", band="#27163F", card="#27163F", rule="#5A3F6B", divider="#3A2452",
    text="#F3EEF6", body="#D6CCDD", label="#B9ABC6", quiet="#A9C48F",
    accent="#95CB78", accent_hover="#C7F0B2", on_accent="#1C0E34", input="#1C0E34", selection="#503463",
    pass_bg="#185562", pass_fg="#ECEDEE", flag_bg="#B38E2F", flag_fg="#011959", fail_bg="#7C1B06", fail_fg="#ECEDEE",
    info_bg="#33204C",
)
SLATE = dict(                                   # grayC, dark end, with batlow's orange
    page="#202020", band="#2C2C2C", card="#2C2C2C", rule="#636363", divider="#414141",
    text="#F2F2F2", body="#D6D6D6", label="#BDBDBD", quiet="#A3A3A3",
    accent="#F19D6B", accent_hover="#FDB4B4", on_accent="#131313", input="#202020", selection="#4E4E4E",
    pass_bg="#185562", pass_fg="#ECEDEE", flag_bg="#B38E2F", flag_fg="#011959", fail_bg="#7C1B06", fail_fg="#ECEDEE",
    info_bg="#383838",
)
CONTRAST = dict(                                # black and white, with lajolla's yellow: every text at least 7:1
    page="#000000", band="#000000", card="#000000", rule="#BDBDBD", divider="#8B8B8B",
    text="#FFFFFF", body="#FFFFFF", label="#EEEEEE", quiet="#F9E384",
    accent="#F9E384", accent_hover="#FFFECB", on_accent="#000000", input="#000000", selection="#195387",
    pass_bg="#003B47", pass_fg="#FFFFFF", flag_bg="#F9E384", flag_fg="#000000", fail_bg="#7C1B06", fail_fg="#FFFFFF",
    info_bg="#131313",
)
THEMES = {"dark": DARK, "slate": SLATE, "plum": PLUM, "contrast": CONTRAST, "light": LIGHT, "cream": CREAM}
THEME_NAMES = {"dark": "&Dark blue (oslo)", "slate": "Dark &grey (grayC)", "plum": "Dark &purple (tokyo)",
               "contrast": "&High contrast", "light": "&Light (oslo)", "cream": "&Cream (lajolla)"}
# text colours of the finding levels on each page colour (each at least 4.5:1)
_ON_DARK = {"critical": "#FDAFA7", "warning": "#E3C16F", "info": "#9DB6E0", "ok": "#7CC6B8"}
_ON_PALE = {"critical": "#7C1B06", "warning": "#7A5A00", "info": "#1F4E79", "ok": "#185562"}
LEVEL_TEXT = {k: (_ON_PALE if k in ("light", "cream") else _ON_DARK) for k in THEMES}


# verdict levels (Interpretation.verdict_level) -> chip colours
LEVEL_CHIP = {"ok": ("pass_bg", "pass_fg"), "info": ("pass_bg", "pass_fg"), "warning": ("flag_bg", "flag_fg"),
              "critical": ("fail_bg", "fail_fg")}


def chip_style(t: dict, level: str) -> str:
    bg, fg = LEVEL_CHIP.get(level, ("pass_bg", "pass_fg"))
    return f"background:{t[bg]};color:{t[fg]};border-radius:6px;padding:4px 10px;font-weight:700"


def _arrow(direction: str, colour: str) -> str:
    """Path of a small SVG chevron in this colour, written once to the temporary folder: Qt style sheets take
    an arrow only as an image, and a styled spin box otherwise shows blank buttons on Windows."""
    folder = os.path.join(tempfile.gettempdir(), "longstone_gui")
    os.makedirs(folder, exist_ok=True)
    path = os.path.join(folder, f"arrow_{direction}_{colour.lstrip('#')}.svg")
    if not os.path.exists(path):
        pts = "2,7 6,3 10,7" if direction == "up" else "2,3 6,7 10,3"
        with open(path, "w", encoding="utf-8") as f:
            f.write(f'<svg xmlns="http://www.w3.org/2000/svg" width="12" height="10" viewBox="0 0 12 10">'
                    f'<polyline points="{pts}" fill="none" stroke="{colour}" stroke-width="1.6" '
                    f'stroke-linecap="round" stroke-linejoin="round"/></svg>')
    return path.replace("\\", "/")


def stylesheet(name: str = "dark") -> str:
    t = THEMES.get(name, DARK)
    up, down = _arrow("up", t["label"]), _arrow("down", t["label"])
    return f"""
* {{ font-family: "Inter", "Segoe UI", "Helvetica Neue", Arial, sans-serif; }}
QMainWindow, QDialog, QWidget#page {{ background: {t['page']}; color: {t['body']}; }}
QWidget {{ color: {t['body']}; }}
QMenuBar {{ background: {t['band']}; color: {t['text']}; border-bottom: 1px solid {t['rule']}; }}
QMenuBar::item:selected, QMenu::item:selected {{ background: {t['selection']}; }}
QMenu {{ background: {t['band']}; color: {t['text']}; border: 1px solid {t['rule']}; }}
QStatusBar {{ background: {t['band']}; color: {t['label']}; border-top: 1px solid {t['divider']}; }}
QFrame#plotcard {{ background: #FFFFFF; border-radius: 12px; }}
QFrame#plotcard QWidget, QFrame#plotcard QToolButton, QFrame#plotcard QLabel {{ background: #FFFFFF; color: #0D1925; }}
QFrame#plotcard QPushButton {{ color: #0D1925; border: 1px solid #B8C3D6; }}
QFrame#card {{ background: {t['card']}; border: 1px solid {t['divider']}; border-radius: 12px; }}
QFrame#verdict {{ background: {t['band']}; border: 1px solid {t['rule']}; border-radius: 12px; }}
QFrame#banner {{ background: {t['info_bg']}; border: 1px solid {t['rule']}; border-radius: 10px; }}
QFrame#alert {{ border: 1px solid {t['fail_bg']}; border-radius: 10px; }}
QLabel#h1 {{ color: {t['text']}; font-size: 20px; font-weight: 700; }}
QLabel#h2 {{ color: {t['text']}; font-size: 14px; font-weight: 600; }}
QLabel#stepno {{ background: {t['rule']}; color: {t['text']}; border-radius: 12px; font-weight: 600;
                 min-width: 24px; max-width: 24px; min-height: 24px; max-height: 24px; }}
QLabel#muted {{ color: {t['label']}; font-size: 12px; }}
QLabel#tilelabel {{ color: {t['label']}; font-size: 12px; }}
QLabel#tilevalue {{ color: {t['text']}; font-size: 20px; font-weight: 700; }}
QLabel#headline {{ color: {t['text']}; font-size: 14px; }}
QGroupBox {{ color: {t['text']}; border: 1px solid {t['divider']}; border-radius: 10px; margin-top: 14px;
             padding: 10px 8px 8px 8px; font-weight: 600; }}
QGroupBox::title {{ subcontrol-origin: margin; left: 10px; padding: 0 4px; }}
QLineEdit, QComboBox, QDoubleSpinBox, QSpinBox {{ background: {t['input']}; color: {t['text']};
    border: 1px solid {t['rule']}; border-radius: 6px; padding: 4px 6px; min-height: 22px; }}
QLineEdit:disabled, QDoubleSpinBox:disabled {{ color: {t['label']}; }}
QAbstractSpinBox {{ padding-right: 20px; }}
QAbstractSpinBox::up-button, QAbstractSpinBox::down-button {{ subcontrol-origin: border; width: 18px;
    background: transparent; border: none; border-left: 1px solid {t['divider']}; }}
QAbstractSpinBox::up-button {{ subcontrol-position: top right; }}
QAbstractSpinBox::down-button {{ subcontrol-position: bottom right; }}
QAbstractSpinBox::up-button:hover, QAbstractSpinBox::down-button:hover {{ background: {t['selection']}; }}
QAbstractSpinBox::up-arrow {{ image: url("{up}"); width: 10px; height: 8px; }}
QAbstractSpinBox::down-arrow {{ image: url("{down}"); width: 10px; height: 8px; }}
QAbstractSpinBox::up-arrow:disabled, QAbstractSpinBox::down-arrow:disabled {{ image: none; }}
QComboBox QAbstractItemView {{ background: {t['band']}; color: {t['text']}; selection-background-color: {t['selection']}; }}
QPushButton {{ background: transparent; color: {t['text']}; border: 1px solid {t['rule']}; border-radius: 8px;
               padding: 6px 12px; min-height: 22px; }}
QPushButton:hover {{ border-color: {t['quiet']}; }}
QPushButton:disabled {{ color: {t['label']}; border-color: {t['divider']}; }}
QPushButton#primary {{ background: {t['accent']}; color: {t['on_accent']}; border: none; font-weight: 700;
                       font-size: 15px; min-height: 34px; }}
QPushButton#primary:hover {{ background: {t['accent_hover']}; }}
QPushButton#primary:disabled {{ background: {t['divider']}; color: {t['label']}; }}
QPushButton#link {{ border: none; padding: 4px 0; color: {t['accent']}; font-weight: 600; }}
QPushButton#link:hover {{ text-decoration: underline; }}
QCheckBox, QRadioButton {{ color: {t['body']}; spacing: 8px; }}
QTabWidget::pane {{ border: none; border-top: 1px solid {t['divider']}; }}
QTabBar::tab {{ background: transparent; color: {t['label']}; padding: 8px 14px; border: none; }}
QTabBar::tab:selected {{ color: {t['text']}; font-weight: 600; border-bottom: 2px solid {t['accent']}; }}
QTabBar::tab:hover {{ color: {t['text']}; }}
QTabWidget#views::pane {{ border: none; }}
QTabWidget#views::tab-bar {{ left: 2px; }}
QTabWidget#views QTabBar::tab {{ padding: 5px 12px; margin: 8px 4px 2px 0; border: 1px solid {t['divider']};
    border-radius: 8px; }}
QTabWidget#views QTabBar::tab:selected {{ background: {t['selection']}; border: 1px solid {t['rule']}; }}
QTableWidget, QListWidget {{ background: {t['page']}; color: {t['body']}; gridline-color: {t['divider']};
    border: 1px solid {t['divider']}; border-radius: 8px; selection-background-color: {t['selection']};
    selection-color: {t['text']}; alternate-background-color: {t['band']}; }}
QHeaderView::section {{ background: {t['band']}; color: {t['label']}; border: none;
    border-bottom: 1px solid {t['divider']}; padding: 6px; font-weight: 500; }}
QTextBrowser, QPlainTextEdit {{ background: {t['page']}; color: {t['body']}; border: 1px solid {t['divider']};
    border-radius: 8px; }}
QScrollArea {{ border: none; background: {t['page']}; }}
QScrollBar:vertical {{ background: {t['page']}; width: 10px; }}
QScrollBar::handle:vertical {{ background: {t['rule']}; border-radius: 5px; min-height: 24px; }}
QScrollBar:horizontal {{ background: {t['page']}; height: 10px; }}
QScrollBar::handle:horizontal {{ background: {t['rule']}; border-radius: 5px; min-width: 24px; }}
QScrollBar::add-line, QScrollBar::sub-line {{ width: 0; height: 0; }}
QScrollBar::add-page, QScrollBar::sub-page {{ background: none; }}
QSplitter::handle {{ background: {t['divider']}; }}
QProgressBar {{ border: 1px solid {t['rule']}; border-radius: 6px; background: {t['page']}; height: 8px; }}
QProgressBar::chunk {{ background: {t['accent']}; }}
QToolTip {{ background: {t['band']}; color: {t['text']}; border: 1px solid {t['rule']}; }}
"""


def html_colours(name: str = "dark") -> dict:
    """Colours for the rich-text result view."""
    return THEMES.get(name, DARK)
