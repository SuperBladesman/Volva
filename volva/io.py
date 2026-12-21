"""
Loading diffraction patterns.

Supported: two- or three-column text (.xy, .xye, .txt, .dat, .csv, .asc) with
any header lines, comma/semicolon/tab/space delimiters and comma decimals;
PANalytical XRDML (.xrdml), including the wavelength recorded by the
instrument.
"""

from __future__ import annotations

import hashlib
import os
import re
import xml.etree.ElementTree as ET
from dataclasses import dataclass, field
from typing import Optional

import numpy as np

from .wording import count


@dataclass
class Pattern:
    two_theta: np.ndarray
    intensity: np.ndarray
    path: str = ""
    sha256: str = ""
    esd: Optional[np.ndarray] = None
    wavelength: Optional[dict] = None     # {'ka1','ka2','ratio'} in nm, if the file records it
    meta: dict = field(default_factory=dict)

    @property
    def name(self) -> str:
        return os.path.basename(self.path) if self.path else "pattern"

    @property
    def step(self) -> float:
        return float(np.median(np.diff(self.two_theta)))


class LoadError(Exception):
    pass


def file_sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_pattern(path: str) -> Pattern:
    """Load a pattern from disk. Raises LoadError with a readable message."""
    try:
        return _load(path)
    except LoadError:
        raise
    except (ValueError, TypeError, AttributeError, IndexError, OSError) as e:      # a damaged or unusual file
        raise LoadError(f"{os.path.basename(path)} could not be read ({type(e).__name__}: {e}).") from e


def _load(path: str) -> Pattern:
    if not os.path.isfile(path):
        raise LoadError(f"File not found: {path}")
    ext = os.path.splitext(path)[1].lower()
    if ext == ".xrdml":
        pat = _load_xrdml(path)
    elif ext == ".cif" or (ext in (".txt", ".dat") and _looks_like_cif(path)):
        pat = _load_pdcif(path)
    elif ext in (".raw", ".brml", ".rd", ".sd"):
        raise LoadError(
            f"{ext} is a binary instrument format. Export the scan as .xy or .xrdml first.")
    else:
        pat = _load_text(path)
    pat.path = os.path.abspath(path)
    pat.sha256 = file_sha256(path)
    _validate(pat)
    return pat


# ---------------------------------------------------------------------------
# Text formats
# ---------------------------------------------------------------------------
_NUM = r"[-+]?(?:\d+[.,]?\d*|[.,]\d+)(?:[eE][-+]?\d+)?"


def _split(line: str):
    line = line.strip()
    if not line:
        return None
    # Delimiter detection: semicolon or tab first (these allow comma decimals)
    if ";" in line:
        parts = line.split(";")
        parts = [p.replace(",", ".") for p in parts]
    elif "\t" in line:
        parts = line.split("\t")
        parts = [p.replace(",", ".") if p.count(",") == 1 and "." not in p else p for p in parts]
    elif "," in line and "." not in line and re.search(r"\s", line):
        # "12,5  300" : comma decimals, whitespace delimiter
        parts = line.replace(",", ".").split()
    elif "," in line and not re.search(r"\s", line):
        parts = line.split(",")
    elif "," in line:
        # "12.3, 456" style
        parts = re.split(r"[,\s]+", line)
    else:
        parts = line.split()
    out = []
    for p in parts:
        p = p.strip()
        if p == "":
            continue
        try:
            out.append(float(p))
        except ValueError:
            return None
    return out if len(out) >= 2 else None


def _load_text(path: str) -> Pattern:
    rows = []
    skipped = 0
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        for raw in f:
            s = raw.strip()
            if not s or s[0] in "#!;%/*[":
                skipped += 1
                continue
            vals = _split(s)
            if vals is None:
                skipped += 1
                continue
            rows.append(vals[:3])
    if len(rows) < 20:
        raise LoadError(
            f"Could not find at least 20 numeric data rows in {os.path.basename(path)} "
            f"({skipped} non-numeric lines skipped).")
    ncol = min(len(r) for r in rows)
    data = np.array([r[:ncol] for r in rows], float)
    esd = data[:, 2] if ncol >= 3 else None
    return Pattern(two_theta=data[:, 0], intensity=data[:, 1], esd=esd,
                   meta={"skipped_lines": skipped, "format": "text"})


# ---------------------------------------------------------------------------
# XRDML
# ---------------------------------------------------------------------------
def _strip_ns(tag: str) -> str:
    return tag.split("}", 1)[-1]


def _load_xrdml(path: str) -> Pattern:
    try:
        root = ET.parse(path).getroot()
    except ET.ParseError as e:
        raise LoadError(f"XRDML could not be parsed: {e}") from e

    def find_all(node, name):
        return [el for el in node.iter() if _strip_ns(el.tag) == name]

    wl = None
    for uw in find_all(root, "usedWavelength"):
        vals = {}
        for ch in uw:
            t = _strip_ns(ch.tag)
            try:
                vals[t] = float(ch.text)
            except (TypeError, ValueError):
                pass
        if "kAlpha1" in vals:
            # XRDML stores Angstrom
            wl = {"ka1": vals["kAlpha1"] / 10.0,
                  "ka2": vals.get("kAlpha2", vals["kAlpha1"]) / 10.0,
                  "ratio": vals.get("ratioKAlpha2KAlpha1", 0.5)}
        break

    dps = find_all(root, "dataPoints")
    if not dps:
        raise LoadError("XRDML contains no dataPoints block.")
    scans = []
    for dp in dps:
        pos = time = inten = tag = None
        att = 1.0
        for ch in dp:
            t = _strip_ns(ch.tag)
            if t == "positions" and ch.get("axis") == "2Theta":
                lp = [c for c in ch if _strip_ns(c.tag) == "listPositions"]
                sp = [c for c in ch if _strip_ns(c.tag) == "startPosition"]
                ep = [c for c in ch if _strip_ns(c.tag) == "endPosition"]
                if lp:
                    pos = np.array(lp[0].text.split(), float)
                elif sp and ep:
                    pos = (float(sp[0].text), float(ep[0].text))
            elif t == "commonCountingTime":
                try:
                    time = float(ch.text)
                except (TypeError, ValueError):
                    pass
            elif t in ("beamAttenuationFactors", "commonBeamAttenuationFactor"):
                att = np.array((ch.text or "").split() or [1.0], float)
            elif t in ("counts", "intensities") and inten is None:
                tag, inten = t, np.array((ch.text or "").split(), float)
                unit = (ch.get("unit") or "").lower()
        if inten is None or pos is None or not len(inten):
            continue
        if tag == "intensities" and time and ("cps" in unit or "per second" in unit):
            inten = inten * time   # cps -> counts (SNIP works in counting statistics)
        if isinstance(pos, tuple):
            pos = np.linspace(pos[0], pos[1], len(inten))
        if len(pos) != len(inten):
            raise LoadError(f"XRDML scan has {len(pos)} positions but {len(inten)} intensities.")
        if tag == "intensities":
            att = 1.0
        elif np.size(att) not in (1, len(inten)):
            raise LoadError(f"XRDML scan has {np.size(att)} attenuation factors but {len(inten)} intensities.")
        order = np.argsort(pos, kind="stable")
        scans.append(dict(tt=pos[order], I=inten[order], att=np.broadcast_to(att, len(inten))[order], time=time))
    if not scans:
        raise LoadError("XRDML has no 2Theta scan with counts.")
    meta = {"format": "xrdml"}
    # <counts> are what the detector saw behind the attenuator, <intensities> are already corrected for it; real
    # files of schema 2.1 and 1.0 with an automatic attenuator show both. One factor for every point changes nothing.
    factors = np.unique(np.concatenate([s["att"] for s in scans]))
    if len(factors) > 1:
        for s in scans:
            s["I"] = s["I"] * s["att"]
        meta["note_attenuator"] = ("XRDML: counts multiplied by the beam attenuator's factors in the file ("
                                   + ", ".join(f"{f:g}" for f in factors) + ").")
    tt, I = _join_scans(scans, meta)
    return Pattern(two_theta=tt, intensity=I, wavelength=wl, meta=meta)


def _join_scans(scans, meta):
    """One pattern from an XRDML file's scans. Repeats on one grid are added; ranges that follow on are joined; a scan
    inside another's range (an aborted repeat, say) is left out. Scans are never interleaved: two scans of different
    counts, sorted together by angle, would read as noise. Anything but a plain join is said in a warning."""
    groups = []
    for s in scans:
        for g in groups:
            if len(g["tt"]) == len(s["tt"]) and np.allclose(g["tt"], s["tt"], rtol=0, atol=0.1 * _step(s["tt"])):
                g["I"], g["n"] = g["I"] + s["I"], g["n"] + 1
                g["time"] = g["time"] + s["time"] if g["time"] and s["time"] else None
                break
        else:
            groups.append(dict(s, n=1))
    repeats = [g for g in groups if g["n"] > 1]
    if repeats:
        meta["warning_repeats"] = (
            f"The file holds {count(max(g['n'] for g in repeats), 'repeat scan')} of one range, which were added "
            "together. If they were measured under different conditions (a temperature or time series, say), export "
            "each scan and analyse it separately.")
    # widest first (then the most repeats), so that a scan inside another's range meets the one that covers it
    kept, left = [], []
    for g in sorted(groups, key=lambda g: (-round(g["tt"][-1] - g["tt"][0], 1), -g["n"])):
        step = _step(g["tt"])
        over = next((k for k in kept if g["tt"][0] >= k["tt"][0] - _step(k["tt"])
                     and g["tt"][-1] <= k["tt"][-1] + 0.5 * _step(k["tt"]) and not _follows(k, g)), None)
        if over is None:
            kept.append(g)
        elif step and abs(step - _step(over["tt"])) > 0.01 * step:
            raise LoadError(
                "Two scans in this XRDML file cover the same angles on different grids "
                f"({_span(over)} in steps of {_step(over['tt']):.4f}° and {_span(g)} in steps of {step:.4f}°), so they "
                "cannot be added. Export the scan you want on its own.")
        else:
            left.append(g)
    if left:
        meta["warning_left_out"] = (
            f"{count(len(left), 'scan')} left out ({', '.join(_span(g) for g in left)}): another scan in the file "
            "covers those angles, on a grid that does not match point for point (an aborted repeat, say).")
    kept.sort(key=lambda g: g["tt"][0])
    tt, I = kept[0]["tt"], kept[0]["I"]
    joins = []
    for g in kept[1:]:
        lo, hi = g["tt"][0], tt[-1]
        new_tt, new_I = g["tt"], g["I"]
        if lo < hi:                                     # an overlap: change over in the middle of it
            mid = (lo + hi) / 2
            tt, I = tt[tt <= mid], I[tt <= mid]
            new_tt, new_I = new_tt[new_tt > mid], new_I[new_tt > mid]
            joins.append(f"{mid:.2f}°")
        tt, I = np.concatenate([tt, new_tt]), np.concatenate([I, new_I])
    if joins:
        meta["warning_overlap"] = f"The file's scans overlap; Völva changes from one to the next at {', '.join(joins)}."
    if len(kept) > 1 and len({round(g["time"], 6) if g["time"] else None for g in kept}) > 1:
        meta["warning_join"] = (
            "The file's scans have different counting times ("
            + ", ".join(f"{_span(g)}: " + (f"{g['time']:g} s" if g["time"] else "not recorded") for g in kept)
            + "), so the intensity may step where they join. Limit 2θ to one of them, or export them on one scale.")
    return tt, I


def _follows(a, b):
    """b starts where a ends: they share an end point at most."""
    return b["tt"][0] >= a["tt"][-1] or b["tt"][-1] <= a["tt"][0]


def _step(tt):
    return float(np.median(np.diff(tt))) if len(tt) > 1 else 0.0


def _span(scan):
    return f"{scan['tt'][0]:.2f}–{scan['tt'][-1]:.2f}°"


# ---------------------------------------------------------------------------
# pdCIF (powder CIF, as distributed by NIST, APS 11-BM, the ICDD and journals)
# ---------------------------------------------------------------------------
# Tag names: IUCr pdCIF dictionary (Toby, 2006, International Tables Vol. G, 3.3).
_PD_X = ("_pd_proc_2theta_corrected", "_pd_meas_2theta_scan", "_pd_meas_angle_2theta",
         "_pd_meas_2theta")
_PD_Y = ("_pd_proc_intensity_total", "_pd_meas_intensity_total", "_pd_meas_counts_total",
         "_pd_proc_intensity_net", "_pd_meas_intensity_net")
_PD_RANGE = ("_pd_meas_2theta_range_", "_pd_proc_2theta_range_")


def _looks_like_cif(path: str) -> bool:
    try:
        with open(path, "r", encoding="utf-8", errors="replace") as f:
            head = f.read(4096)
    except OSError:
        return False
    return bool(re.search(r"^\s*data_", head, re.M)) and "_pd_" in head


def _cif_number(v):
    """A CIF number, with any standard uncertainty in brackets: '123.4(5)' -> (123.4, 0.5)."""
    if v is None:
        return np.nan, np.nan
    v = v.strip().strip("'\"")
    if v in ("?", "."):
        return np.nan, np.nan
    m = re.fullmatch(r"([-+]?\d*\.?\d*(?:[eE][-+]?\d+)?)(?:\((\d+)\))?", v)
    if not m or m.group(1) in ("", "+", "-", "."):
        return np.nan, np.nan
    num = float(m.group(1))
    if not m.group(2):
        return num, np.nan
    mant = m.group(1).split("e")[0].split("E")[0]
    dec = len(mant.split(".")[1]) if "." in mant else 0
    su = float(m.group(2)) * 10.0 ** (-dec)
    if "e" in m.group(1).lower():
        su *= 10.0 ** int(m.group(1).lower().split("e")[1])
    return num, su


_CALC_TOKEN = re.compile(r"(?:^|[^a-z])calc(?:ulated)?(?:$|[^a-z])")


def _pdcif_blocks(doc):
    """Every block with a powder pattern: (block name, x tag or 'range', y tag, n points, is_calc)."""
    found = []
    for b in doc:
        bid = (b.find_value("_pd_block_id") or "").lower()
        # a calculated pattern's block is named by a separate token (NIST's ..._calc, GSAS-II's ..._calc_..);
        # a measured scan of calcite or a calcined sample is not one (review of #67, finding 4)
        is_calc = bool(_CALC_TOKEN.search(b.name.lower()) or _CALC_TOKEN.search(bid))
        ycol = next((t for t in _PD_Y if b.find_loop(t)), None)
        if ycol is None:
            continue
        xcol = next((t for t in _PD_X if b.find_loop(t)), None)
        if xcol is None and any(b.find_value(r + "min") for r in _PD_RANGE):
            xcol = "range"
        if xcol is None:
            continue
        found.append((b.name, xcol, ycol, len(b.find_loop(ycol)), is_calc))
    return found


def _pdcif_wavelength(doc):
    """Wavelength(s) in nm from any block: a single value, or a Kα1/Kα2 loop with weights."""
    for b in doc:
        wl = b.find_loop("_diffrn_radiation_wavelength")
        if len(wl) > 1:
            vals = [_cif_number(v)[0] for v in wl]
            wts = [_cif_number(v)[0] for v in b.find_loop("_diffrn_radiation_wavelength_wt")] or [1.0, 0.5]
            if np.isfinite(vals[0]):
                ratio = wts[1] / wts[0] if len(wts) > 1 and wts[0] else 0.5
                return {"ka1": vals[0] / 10.0, "ka2": vals[1] / 10.0, "ratio": float(ratio)}
        for tag in ("_diffrn_radiation_wavelength", "_pd_instr_diffrn_radiation_wavelength"):
            v = _cif_number(b.find_value(tag))[0]
            if np.isfinite(v) and v > 0:
                # one wavelength: monochromatic (synchrotron, Kα1 monochromator or neutrons)
                return {"ka1": v / 10.0, "ka2": v / 10.0, "ratio": 0.0}
    return None


def _load_pdcif(path: str) -> Pattern:
    try:
        import gemmi
        doc = gemmi.cif.read_file(path)
    except Exception as e:  # gemmi raises RuntimeError / ValueError on syntax errors
        raise LoadError(f"CIF could not be parsed: {e}") from e
    blocks = _pdcif_blocks(doc)
    data = [b for b in blocks if not b[4]]
    if not data:
        if blocks:
            raise LoadError("This CIF holds only calculated powder patterns, no measured data.")
        raise LoadError("This CIF holds no powder pattern (no _pd_meas_ or _pd_proc_ intensity loop). "
                        "Is it a structure CIF? Load it as a phase instead.")
    # Prefer measured data on a corrected angle scale, then the longest measured pattern.
    data.sort(key=lambda t: (t[1] != "_pd_proc_2theta_corrected", -t[3]))
    name, xcol, ycol, n, _ = data[0]
    b = doc.find_block(name)
    y = np.array([_cif_number(v)[0] for v in b.find_loop(ycol)])
    su = np.array([_cif_number(v)[1] for v in b.find_loop(ycol)])
    if xcol == "range":
        pre = next(r for r in _PD_RANGE if b.find_value(r + "min"))
        lo = _cif_number(b.find_value(pre + "min"))[0]
        hi = _cif_number(b.find_value(pre + "max"))[0]
        x = np.linspace(lo, hi, len(y))
    else:
        x = np.array([_cif_number(v)[0] for v in b.find_loop(xcol)])
    esd = None
    w = b.find_loop("_pd_proc_ls_weight")
    if len(w) == len(y):
        w = np.array([_cif_number(v)[0] for v in w])
        with np.errstate(divide="ignore", invalid="ignore"):
            esd = np.where(w > 0, 1.0 / np.sqrt(w), np.nan)
    elif np.isfinite(su).any():
        esd = su
    meta = {"format": "pdcif", "pdcif_block": name, "pdcif_x": xcol, "pdcif_y": ycol}
    others = [t[0] for t in blocks if t[0] != name]
    if others:
        meta["note_pdcif"] = (f"pdCIF: used block '{name}' ({ycol} against {xcol}); "
                              f"{count(len(others), 'other pattern block')} not used: {', '.join(others)}.")
    phase_name = b.find_value("_pd_proc_info_phase_name") or b.find_value("_pd_meas_info_phase_name")
    if phase_name:
        meta["sample"] = phase_name.strip("'\"")
    return Pattern(two_theta=x, intensity=y, esd=esd, wavelength=_pdcif_wavelength(doc), meta=meta)


# ---------------------------------------------------------------------------
def _validate(p: Pattern):
    tt, I = p.two_theta, p.intensity
    ok = np.isfinite(tt) & np.isfinite(I)
    tt, I = tt[ok], I[ok]
    if len(tt) < 20:
        raise LoadError("Fewer than 20 valid data points.")
    if np.any(tt <= 0) or np.any(tt >= 180):
        raise LoadError("First column does not look like 2θ in degrees (values outside 0–180).")
    order = np.argsort(tt)
    tt, I = tt[order], I[order]
    # Remove duplicate 2theta values
    keep = np.concatenate([[True], np.diff(tt) > 0])
    tt, I = tt[keep], I[keep]
    if p.esd is not None:
        p.esd = p.esd[ok][order][keep]
    if len(tt) < 20:
        raise LoadError("Fewer than 20 valid data points.")
    steps = np.diff(tt)
    if np.max(steps) > 5 * np.median(steps):
        p.meta["warning_step"] = (
            f"Non-uniform step: largest gap {np.max(steps):.3f}° vs median {np.median(steps):.4f}°.")
    if np.median(steps) > 0.05:
        p.meta["warning_coarse"] = (
            f"Coarse step ({np.median(steps):.3f}°). Sharp peaks may be under-sampled; "
            "0.02° or finer is recommended for line-profile analysis.")
    if np.min(I) < 0:
        p.meta["warning_negative"] = "Negative intensities present (already background-subtracted?)."
    p.two_theta, p.intensity = tt, I
