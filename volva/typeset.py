"""
Symbols set for display: rich text (HTML) for the window, mathtext for the plots (#74).

The analysis writes its symbols in plain form (L_vol, Λ_c, B_rod, χ²_red, Kα1), which the .txt report and
the CSV column names keep: plain text cannot carry subscripts, and scripts read those names. Where text is
shown, rich() turns the plain forms into real subscripts and superscripts, with quantity symbols in italic,
and mt() does the same for matplotlib.
"""

from __future__ import annotations

import html
import re

# plain form, HTML, mathtext. Longer forms first, so that L_vol is not read as L_v + "ol".
_SYMBOLS = [
    ("χ²_red", "χ<sup>2</sup><sub>red</sub>", r"$\chi^2_\mathrm{red}$"),
    ("χ²ν", "χ<sup>2</sup><sub>ν</sub>", r"$\chi^2_\nu$"),
    ("L_vol", "<i>L</i><sub>vol</sub>", r"$L_\mathrm{vol}$"),
    ("L_area", "<i>L</i><sub>area</sub>", r"$L_\mathrm{area}$"),
    ("L_ab", "<i>L</i><sub><i>ab</i></sub>", r"$L_{ab}$"),
    ("L_c", "<i>L</i><sub><i>c</i></sub>", r"$L_c$"),
    ("Λ_c", "Λ<sub><i>c</i></sub>", r"$\Lambda_c$"),
    ("B_rod", "<i>B</i><sub>rod</sub>", r"$B_\mathrm{rod}$"),
    ("e_WH", "<i>e</i><sub>WH</sub>", r"$e_\mathrm{WH}$"),
    ("e_ab", "<i>e</i><sub><i>ab</i></sub>", r"$e_{ab}$"),
    ("β_obs", "β<sub>obs</sub>", r"$\beta_\mathrm{obs}$"),
    ("β_inst", "β<sub>inst</sub>", r"$\beta_\mathrm{inst}$"),
    ("β_s", "β<sub>s</sub>", r"$\beta_\mathrm{s}$"),
    ("β_L", "β<sub>L</sub>", r"$\beta_\mathrm{L}$"),
    ("β_G", "β<sub>G</sub>", r"$\beta_\mathrm{G}$"),
    ("β*L", "β*<sub>L</sub>", r"$\beta^*_\mathrm{L}$"),
    ("βᵢ", "β<sub>i</sub>", r"$\beta_\mathrm{i}$"),
    ("Kα₁", "Kα<sub>1</sub>", r"K$\alpha_1$"),
    ("Kα₂", "Kα<sub>2</sub>", r"K$\alpha_2$"),
    ("Kα1", "Kα<sub>1</sub>", r"K$\alpha_1$"),
    ("Kα2", "Kα<sub>2</sub>", r"K$\alpha_2$"),
    ("LaB₆", "LaB<sub>6</sub>", r"LaB$_6$"),
    ("LaB6", "LaB<sub>6</sub>", r"LaB$_6$"),
    ("CeO₂", "CeO<sub>2</sub>", r"CeO$_2$"),
    ("CeO2", "CeO<sub>2</sub>", r"CeO$_2$"),
    ("R²", "<i>R</i><sup>2</sup>", r"$R^2$"),
    ("FWHM²", "FWHM<sup>2</sup>", r"FWHM$^2$"),
    ("tan²θ", "tan<sup>2</sup>θ", r"$\tan^2\theta$"),
    ("10⁻³", "10<sup>−3</sup>", r"$10^{-3}$"),
    ("nm⁻¹", "nm<sup>−1</sup>", r"nm$^{-1}$"),
    ("d*", "<i>d</i>*", r"$d^*$"),
]
# a symbol stands alone: no letter, digit or underscore runs on either side of it ("L_vol_nm" is a column name)
_EDGE = r"(?<![A-Za-z0-9_]){}(?![A-Za-z0-9_])"
_HTML = [(re.compile(_EDGE.format(re.escape(html.escape(p)))), h) for p, h, _ in _SYMBOLS]
_MATH = [(re.compile(_EDGE.format(re.escape(p))), m) for p, _, m in _SYMBOLS]


def rich(text) -> str:
    """Plain analysis text as HTML for a Qt rich-text widget: escaped, with real subscripts and superscripts."""
    s = html.escape(str(text))
    for pat, h in _HTML:
        s = pat.sub(lambda _m, h=h: h, s)
    return s


def mt(text) -> str:
    """Plain text with its symbols as matplotlib mathtext."""
    s = str(text).replace("$", r"\$")
    for pat, m in _MATH:
        s = pat.sub(lambda _m, m=m: m, s)
    return s


_SCREW = re.compile(r"^([2346])([1-5])$")


def hm(symbol: str) -> str:
    """A Hermann–Mauguin space-group symbol as HTML: lattice and glide letters in italic, screw axes with
    subscripts and rotoinversions with a bar (P 63 m c → P6₃mc, R -3 m → R3̄m); a full monoclinic
    symbol is shortened (P 1 21/c 1 → P2₁/c). A symbol not written with
    spaces between its parts (a number, or 'P63mc') is shown as given."""
    s = str(symbol).strip()
    s = re.sub(r"\s*:\s*[HhRr12]$", "", s)        # origin or axes choice
    parts = s.split()
    if len(parts) < 2:
        return html.escape(s)
    if len(parts) == 4 and parts[1:].count("1") == 2:
        # a full monoclinic symbol (P 1 21/c 1) in its usual short form (P21/c)
        parts = [parts[0], next(x for x in parts[1:] if x != "1")]
    out = [f"<i>{html.escape(parts[0])}</i>"]
    for part in parts[1:]:
        pieces = []
        for k, axis in enumerate(part.split("/")):
            if axis.startswith("-") and axis[1:].isdigit():
                pieces.append(f"<span style='text-decoration:overline'>{axis[1:]}</span>")
            elif _SCREW.match(axis):
                n, m = _SCREW.match(axis).groups()
                pieces.append(f"{n}<sub>{m}</sub>")
            elif axis.isalpha():
                pieces.append(f"<i>{html.escape(axis)}</i>")
            else:
                pieces.append(html.escape(axis))
        out.append("/".join(pieces))
    return "".join(out)
