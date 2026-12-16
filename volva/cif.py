"""
Phases for indexing: read from a CIF, or given as a cell and a space-group symbol.

CIFs are read with gemmi. Before gemmi sees a file, each repair below tests the
text for one known fault and fixes it, and every change is recorded in
``Phase.notes``. No rule is keyed on the program that wrote the file: many files
pass through COD or other programs on the way, so the name in a file is no guide.
The repairs follow the reading stage of Eir (the same author's bond valence tool),
which found these faults in files written by thirteen programs:

- encoding faults, such as double-encoded non-breaking spaces;
- "data_" followed by a space, and duplicate block names;
- a space-group name of several words left unquoted (R -3 m);
- quoted numbers in the atom-site loop, which gemmi reads as NaN without an error;
- loops holding nothing but "?" or ".";
- several data blocks, of which the first may hold no atoms (a "global" block);
- rhombohedral groups written in the reverse setting, which gemmi does not accept.

The file's own symmetry operators are also compared with the group read from its
symbol. A mismatch is reported in the notes, not resolved silently.
"""

from __future__ import annotations

import os
import re
import unicodedata
from dataclasses import dataclass, field
from typing import List, Optional, Sequence

import gemmi

from .wording import count
from . import constants as C

# Tags whose value is a space-group name that may contain spaces.
_SG_NAME_TAGS = ("_symmetry_space_group_name_h-m", "_space_group_name_h-m_alt",
                 "_symmetry_space_group_name_hall", "_space_group_name_hall")
_PLACEHOLDERS = {"?", "."}
_QUOTED_NUMBER = re.compile(r"""^(['"])(-?\d*\.?\d+(?:[eE][-+]?\d+)?(?:\(\d+\))?)\1$""")


class CifError(ValueError):
    """The file cannot be read as a crystal structure, even after the repairs.

    When the file's cell does not fit its space group, ``cell`` and ``space_group`` carry what the file
    says, so that the window can offer them for correction by hand (#74)."""

    def __init__(self, message, cell=None, space_group=None, name=None):
        super().__init__(message)
        self.cell = cell
        self.space_group = space_group
        self.name = name


@dataclass
class Phase:
    """A phase to index against. ``cell`` is (a, b, c, alpha, beta, gamma) in Å and degrees."""
    name: str
    cell: tuple
    space_group: str                     # gemmi's name with setting, e.g. "R 3 m:H"
    source: str                          # file name, or "cell"
    notes: List[str] = field(default_factory=list)
    small: Optional[gemmi.SmallStructure] = field(default=None, repr=False)
    sha256: str = ""                     # of the CIF, when read from one

    @property
    def has_atoms(self) -> bool:
        return self.small is not None and len(self.small.sites) > 0

    @property
    def spacegroup(self) -> gemmi.SpaceGroup:
        return gemmi.find_spacegroup_by_name(self.space_group)

    @property
    def unit_cell(self) -> gemmi.UnitCell:
        return gemmi.UnitCell(*self.cell)

    def to_dict(self) -> dict:
        return dict(name=self.name, cell=list(self.cell), space_group=self.space_group, source=self.source,
                    sha256=self.sha256, notes=list(self.notes))


# ----------------------------------------------------------------- text repairs
_DASHES = "\u2010\u2011\u2012\u2013\u2014\u2015\u2212\ufe63\uff0d"


def _to_ascii(text: str, notes: List[str]) -> str:
    """Spaces of every kind become spaces and dashes (minus signs included) become hyphens, so that a
    coordinate written with a typographic minus still reads as a number; anything else non-ASCII is
    transliterated."""
    spaces = ("\u00a0", "\u2009", "\u202f")
    n_space = sum(text.count(c) for c in spaces)
    fixed = text.replace("\u00c2\u00a0", " ")
    for c in spaces:
        fixed = fixed.replace(c, " ")
    n_dash = sum(fixed.count(c) for c in _DASHES)
    for c in _DASHES:
        fixed = fixed.replace(c, "-")
    out, changed = [], 0
    for ch in fixed:
        if ord(ch) < 128:
            out.append(ch)
            continue
        base = unicodedata.normalize("NFKD", ch).encode("ascii", "ignore").decode("ascii")
        out.append(base if base else "?")
        changed += 1
    parts = []
    if n_space:
        parts.append(f"{n_space} non-breaking or thin space{'s' if n_space > 1 else ''} became "
                     f"{'spaces' if n_space > 1 else 'a space'}")
    if n_dash:
        parts.append(f"{n_dash} dash{'es' if n_dash > 1 else ''} or minus sign{'s' if n_dash > 1 else ''} became "
                     f"{'hyphens' if n_dash > 1 else 'a hyphen'}")
    if changed:
        other = " other" if parts else ""
        parts.append(f"{changed}{other} non-ASCII character{'s were' if changed > 1 else ' was'} transliterated")
    if parts:
        notes.append("Normalised the text to ASCII: " + (", ".join(parts[:-1]) + " and " + parts[-1]
                                                         if len(parts) > 1 else parts[0]) + ".")
    return "".join(out)


def _fix_data_headers(text: str, notes: List[str]) -> str:
    lines = text.splitlines()
    seen, n_space, n_dup = {}, 0, 0
    for i, line in enumerate(lines):
        m = re.match(r"^(\s*)data_(\s*)(\S*)(.*)$", line, flags=re.IGNORECASE)
        if not m or line.lstrip().startswith("#"):
            continue
        if m.group(2) and m.group(3):
            n_space += 1
        name = m.group(3) or "unnamed"
        key = name.lower()
        if key in seen:
            seen[key] += 1
            name = f"{name}_{seen[key]}"
            n_dup += 1
        else:
            seen[key] = 1
        lines[i] = f"{m.group(1)}data_{name}{m.group(4)}"
    if n_space:
        notes.append(f"Removed the space after 'data_' in {count(n_space, 'block header')}.")
    if n_dup:
        notes.append(f"Renamed {count(n_dup, 'data block')} that repeated an earlier block's name.")
    return "\n".join(lines) + "\n"


def _quote_sg_names(text: str, notes: List[str]) -> str:
    lines = text.splitlines()
    n = 0
    for i, line in enumerate(lines):
        parts = line.strip().split(None, 1)
        if len(parts) == 2 and parts[0].lower() in _SG_NAME_TAGS:
            val = parts[1].strip()
            if val[:1] not in ("'", '"', ";") and len(val.split()) > 1:
                lines[i] = f"{parts[0]} '{val}'"
                n += 1
    if n:
        notes.append(f"Quoted {count(n, 'space-group name')} written as several unquoted words.")
    return "\n".join(lines) + "\n"


def _tokens(line: str) -> List[str]:
    """Split a CIF data line into tokens, keeping quoted strings whole (with their quotes)."""
    return re.findall(r"""'[^']*'(?=\s|$)|"[^"]*"(?=\s|$)|\S+""", line)


def _fix_loops(text: str, notes: List[str]) -> str:
    """Unquote numbers in atom-site loops; drop loops that hold only placeholders."""
    lines = text.splitlines()
    out, i, n_unquoted, n_dropped = [], 0, 0, 0
    while i < len(lines):
        if lines[i].strip().lower() != "loop_":
            out.append(lines[i])
            i += 1
            continue
        j = i + 1
        tags = []
        while j < len(lines) and lines[j].strip().startswith("_"):
            tags.append(lines[j].strip().split()[0].lower())
            j += 1
        k = j
        rows = []
        while k < len(lines):
            s = lines[k].strip()
            if not s or s.startswith("_") or s.lower().startswith(("loop_", "data_")) or s.startswith(";"):
                break
            rows.append(lines[k])
            k += 1
        values = [t for r in rows for t in _tokens(r) if not t.startswith("#")]
        if values and all(v in _PLACEHOLDERS for v in values):
            n_dropped += 1
            i = k
            continue
        if any(t.startswith("_atom_site_") for t in tags):
            new_rows = []
            for r in rows:
                toks = _tokens(r)
                fixed = []
                for t in toks:
                    m = _QUOTED_NUMBER.match(t)
                    if m:
                        fixed.append(m.group(2))
                        n_unquoted += 1
                    else:
                        fixed.append(t)
                new_rows.append(" ".join(fixed))
            rows = new_rows
        out.extend(lines[i:j])
        out.extend(rows)
        i = k
    if n_unquoted:
        notes.append(f"Unquoted {count(n_unquoted, 'number')} in the atom-site loop (gemmi would read "
                     f"{'it' if n_unquoted == 1 else 'them'} as NaN).")
    if n_dropped:
        notes.append(f"Dropped {count(n_dropped, 'loop')} holding only '?' or '.'.")
    return "\n".join(out) + "\n"


def repair_text(text: str, notes: Optional[List[str]] = None) -> str:
    """Apply every text repair in order and record what changed."""
    notes = notes if notes is not None else []
    text = _to_ascii(text, notes)
    text = _fix_data_headers(text, notes)
    text = _quote_sg_names(text, notes)
    text = _fix_loops(text, notes)
    return text


# ----------------------------------------------------------------- structure
def _block_has(block, tag) -> bool:
    return block.find_value(tag) is not None or len(block.find_loop(tag)) > 0


def _pick_block(doc, wanted: Optional[str], notes: List[str]):
    blocks = list(doc)
    if wanted:
        for b in blocks:
            if b.name.lower() == wanted.lower():
                return b
        raise CifError(f"No data block named '{wanted}'; the file has: {', '.join(b.name for b in blocks)}.")
    with_atoms = [b for b in blocks if _block_has(b, "_cell_length_a") and _block_has(b, "_atom_site_fract_x")]
    with_cell = [b for b in blocks if _block_has(b, "_cell_length_a")]
    pick = (with_atoms or with_cell or [None])[0]
    if pick is None:
        raise CifError("No data block gives a unit cell.")
    if len(blocks) > 1:
        notes.append(f"The file has {len(blocks)} data blocks; read '{pick.name}'"
                     + (", the first with a cell and atom sites." if with_atoms else ", the first with a cell."))
        if len(with_atoms) > 1:
            notes.append(f"{len(with_atoms)} blocks have atom sites; choose another with block=… if needed.")
    return pick


def _file_ops(block) -> List[gemmi.Op]:
    for tag in ("_space_group_symop_operation_xyz", "_symmetry_equiv_pos_as_xyz"):
        col = block.find_loop(tag)
        if len(col):
            return [gemmi.Op(gemmi.cif.as_string(v).strip()) for v in col]
    return []


_REVERSE = {(8, 16, 8), (16, 8, 16)}   # centring translations of the reverse setting, in 1/24
_OBVERSE = {(16, 8, 8), (8, 16, 16)}


def _centring(ops: Sequence[gemmi.Op]) -> set:
    ident = [[24, 0, 0], [0, 24, 0], [0, 0, 24]]
    return {tuple(int(t) % 24 for t in op.tran) for op in ops if op.rot == ident and any(op.tran)}


def _op_set(g: gemmi.GroupOps) -> set:
    """Every operation of a group, with translations reduced into the cell, for comparing groups."""
    return {(tuple(tuple(r) for r in op.rot), tuple(int(t) % 24 for t in op.tran)) for op in g}


def phase_from_cif(path: str, block: Optional[str] = None, name: Optional[str] = None,
                   cell: Optional[Sequence[float]] = None) -> Phase:
    """Read the phase from a CIF, after the repairs above. Raises CifError if it cannot.

    cell replaces the file's cell, keeping its atoms and space group: for a file whose cell does not have the
    symmetry of its space group, corrected by hand (#74)."""
    import hashlib
    with open(path, "rb") as f:
        raw = f.read()
    fname = os.path.basename(path)
    try:
        return _phase_from_text(raw, fname, block, name, hashlib.sha256(raw).hexdigest(), cell)
    except CifError:
        raise
    except Exception as e:  # gemmi raises RuntimeError and others on malformed input
        raise CifError(f"{fname}: not readable ({type(e).__name__}: {e}).") from e


def _phase_from_text(raw: bytes, fname: str, block, name, sha, cell_override=None) -> Phase:
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError:
        text = raw.decode("latin-1")
    notes: List[str] = []
    text = repair_text(text, notes)
    try:
        doc = gemmi.cif.read_string(text)
    except Exception as e:  # gemmi raises RuntimeError with the line number
        raise CifError(f"{fname}: not readable as CIF after the repairs ({e}).") from e
    b = _pick_block(doc, block, notes)
    try:
        small = gemmi.make_small_structure_from_block(b)
    except Exception as e:
        raise CifError(f"{fname}: no structure could be read from block '{b.name}' ({e}).") from e

    # gemmi fills missing cell parameters with 1 Å and 90°, without a word, so the tags are read here.
    raw_cell = _raw_cell(b)
    missing = [t for t, v in zip(_CELL_TAGS, raw_cell) if v is None]
    cell = (small.cell.a, small.cell.b, small.cell.c, small.cell.alpha, small.cell.beta, small.cell.gamma)
    if raw_cell[0] is None:
        raise CifError(f"{fname}: block '{b.name}' gives no _cell_length_a.")
    if cell_override is not None:
        new = tuple(float(x) for x in cell_override)
        if len(new) != 6 or not all(x == x and x > 0 for x in new):
            raise CifError(f"{fname}: the cell entered by hand is incomplete ({new}).")
        notes.append(f"The file's cell (a {cell[0]:g}, b {cell[1]:g}, c {cell[2]:g} Å; α {cell[3]:g}, β {cell[4]:g}, "
                     f"γ {cell[5]:g}°) was replaced by one entered by hand (a {new[0]:g}, b {new[1]:g}, "
                     f"c {new[2]:g} Å; α {new[3]:g}, β {new[4]:g}, γ {new[5]:g}°); the atoms are the file's.")
        cell, missing = new, []
        small.cell = gemmi.UnitCell(*cell)
    if not missing and not all(x == x and x > 0 for x in cell):
        raise CifError(f"{fname}: the cell is incomplete ({cell}).")
    try:
        ops = _file_ops(b)
    except Exception as e:
        raise CifError(f"{fname}: a symmetry operator could not be read ({e}).") from e

    named = None
    for tag in ("_space_group_name_H-M_alt", "_symmetry_space_group_name_H-M"):
        v = b.find_value(tag)
        if v is not None and gemmi.cif.as_string(v).strip() not in ("", "?", "."):
            try:
                named = gemmi.find_spacegroup_by_name(gemmi.cif.as_string(v).strip(), cell[3], cell[5])
            except Exception:
                named = None
            if named is not None:
                break

    sg = None
    if ops and _centring(ops) == _REVERSE:
        # The reverse setting is the obverse one turned by 180 degrees about c: (x, y, z) -> (-x, -y, z),
        # which also changes the sign of U13 and U23.
        for s in small.sites:
            f_ = s.fract
            s.fract = gemmi.Fractional((-f_.x) % 1.0, (-f_.y) % 1.0, f_.z)
            a = s.aniso
            if a.nonzero():
                s.aniso = gemmi.SMat33f(a.u11, a.u22, a.u33, a.u12, -a.u13, -a.u23)
        t = gemmi.Op("-x,-y,z")
        sg = gemmi.find_spacegroup_by_ops(gemmi.GroupOps([t * op * t for op in ops]))
        if sg is None:
            raise CifError(f"{fname}: reverse rhombohedral setting, and no standard group matches its "
                           "operators after conversion.")
        notes.append("Converted from the reverse to the obverse rhombohedral setting, (x, y, z) -> (-x, -y, z); "
                     "hkl are given in the obverse setting, where -h + k + l = 3n.")
    elif ops:
        # The operators fix the setting (rhombohedral or hexagonal axes, origin choice), which a symbol
        # alone may not; so they decide, and the symbol is only compared with them.
        g = gemmi.GroupOps(ops)
        sg = gemmi.find_spacegroup_by_ops(g)
        if sg is None:
            g.add_missing_elements()
            sg = gemmi.find_spacegroup_by_ops(g)
            if sg is not None:
                notes.append(f"The file lists only some of the operators of {sg.xhm()}; the rest were generated.")
        if sg is None:
            if named is None:
                raise CifError(f"{fname}: its symmetry operators match no space group, and it names none.")
            sg = named
            notes.append(f"The file's operators match no standard group; the named group {named.xhm()} is used.")
        elif named is None:
            notes.append(f"No usable space-group symbol; the group {sg.xhm()} was found from the file's operators.")
        elif named.number != sg.number:
            notes.append(f"The file names {named.xhm()}, but its {len(ops)} symmetry operators are those of "
                         f"{sg.xhm()}. The operators are used; check the file.")
    else:
        sg = named
    if sg is None:
        sg = _from_number(b, fname, notes)
    if sg is None:
        raise CifError(f"{fname}: no space group could be read (no usable symbol or operators).")
    if missing:
        cell = _complete_cell(raw_cell, sg, fname, missing, notes)
        small.cell = gemmi.UnitCell(*cell)
    sym, dev_len, dev_ang = symmetrise_cell(cell, sg)
    if dev_len > C.CELL_LENGTH_TOL or dev_ang > C.CELL_ANGLE_TOL:
        raise CifError(f"{fname}: the cell (a {cell[0]:g}, b {cell[1]:g}, c {cell[2]:g} Å; α {cell[3]:g}, "
                       f"β {cell[4]:g}, γ {cell[5]:g}°) does not have the symmetry of {sg.xhm()} "
                       f"({sg.crystal_system_str()}). One of them is wrong in the file; correct it, or enter "
                       "the cell and space group by hand.",
                       cell=[float(v) for v in cell], space_group=sg.xhm(), name=os.path.splitext(fname)[0])
    if dev_len > 0 or dev_ang > 0:
        notes.append(f"The cell was made exact for {sg.xhm()} (largest change {100 * dev_len:.2g} % in a length, "
                     f"{dev_ang:.2g}° in an angle; the file's values are rounded or slightly off).")
        cell = sym
        small.cell = gemmi.UnitCell(*cell)

    # Put every site's images in the cell, with occupancies of special positions reduced to match,
    # so that structure factors are summed over the whole cell.
    small.symops = [op.triplet() for op in sg.operations()]
    small.determine_and_set_spacegroup("S")
    small.setup_cell_images()
    small.change_occupancies_to_crystallographic()

    bad = [s.label for s in small.sites if not all(v == v for v in (s.fract.x, s.fract.y, s.fract.z))]
    if bad:
        raise CifError(f"{fname}: sites without coordinates after the repairs: {', '.join(bad)}.")
    if not small.sites:
        notes.append("The file has no atom sites; reflection positions only, without calculated intensities.")

    nm = name or (b.name if b.name and b.name.lower() not in ("unnamed", "global") else
                  os.path.splitext(fname)[0])
    return Phase(name=nm, cell=tuple(float(x) for x in cell), space_group=sg.xhm(), source=fname,
                 notes=notes, small=small if small.sites else None, sha256=sha)


def phase_from_cell(cell: Sequence[float], symbol: str, name: Optional[str] = None) -> Phase:
    """A phase from six cell parameters (Å, degrees) and a space-group symbol or number."""
    if len(cell) != 6:
        raise CifError("A cell needs six values: a, b, c, alpha, beta, gamma.")
    s = str(symbol).strip()
    try:
        sg = (gemmi.find_spacegroup_by_number(int(s)) if s.isdigit()
              else gemmi.find_spacegroup_by_name(s, float(cell[3]), float(cell[5])))
    except Exception:
        sg = None
    if sg is None:
        raise CifError(f"Space group '{symbol}' not recognised.")
    if not all(float(x) > 0 for x in cell):
        raise CifError(f"Cell parameters must be positive ({tuple(cell)}).")
    sym, dl, da = symmetrise_cell(cell, sg)
    if dl > C.CELL_LENGTH_TOL or da > C.CELL_ANGLE_TOL:
        raise CifError(f"The cell (a {cell[0]:g}, b {cell[1]:g}, c {cell[2]:g} Å; α {cell[3]:g}, β {cell[4]:g}, "
                       f"γ {cell[5]:g}°) does not have the symmetry of {sg.xhm()} ({sg.crystal_system_str()}).")
    notes = ([f"The cell was made exact for {sg.xhm()} (largest change {100 * dl:.2g} % in a length, {da:.2g}° in "
              "an angle)."] if dl > 0 or da > 0 else [])
    return Phase(name=name or sg.hm.replace(" ", ""), cell=tuple(float(x) for x in sym), space_group=sg.xhm(),
                 source="cell", notes=notes)


def symmetrise_cell(cell, sg):
    """The cell made exact for the space group's crystal system (equal lengths averaged, fixed angles set),
    with the largest relative change in a length and the largest change in an angle (degrees)."""
    a, b, c, al, be, ga = (float(x) for x in cell)
    system = sg.crystal_system_str()
    rhombo_axes = system == "trigonal" and sg.ext == "R"
    if system == "cubic":
        a = b = c = (a + b + c) / 3
        al = be = ga = 90.0
    elif rhombo_axes:
        a = b = c = (a + b + c) / 3
        al = be = ga = (al + be + ga) / 3
    elif system in ("hexagonal", "trigonal"):
        a = b = (a + b) / 2
        al, be, ga = 90.0, 90.0, 120.0
    elif system == "tetragonal":
        a = b = (a + b) / 2
        al = be = ga = 90.0
    elif system == "orthorhombic":
        al = be = ga = 90.0
    elif system == "monoclinic":
        axis = sg.monoclinic_unique_axis()
        al = al if axis == "a" else 90.0
        be = be if axis == "b" else 90.0
        ga = ga if axis == "c" else 90.0
    # where the inputs already agree, keep them exactly (an average of equal floats can differ in the last bit)
    out = tuple(float(x) if abs(float(x) - y) <= 1e-12 * max(abs(y), 1.0) else y for x, y in zip(cell, (a, b, c, al, be, ga)))
    dl = max(abs(float(x) - y) / y for x, y in zip(cell[:3], out[:3]))
    da = max(abs(float(x) - y) for x, y in zip(cell[3:], out[3:]))
    return out, (float(dl) if dl > 1e-9 else 0.0), (float(da) if da > 1e-9 else 0.0)


_CELL_TAGS = ("_cell_length_a", "_cell_length_b", "_cell_length_c",
              "_cell_angle_alpha", "_cell_angle_beta", "_cell_angle_gamma")


def _raw_cell(b):
    out = []
    for t in _CELL_TAGS:
        v = b.find_value(t)
        txt = gemmi.cif.as_string(v).strip() if v is not None else ""
        try:
            out.append(float(re.sub(r"\(\d+\)$", "", txt)) if txt not in ("", "?", ".") else None)
        except ValueError:
            out.append(None)
    return out


def _complete_cell(raw, sg, fname, missing, notes):
    """Fill the cell parameters a file leaves out, where the crystal system fixes them; else refuse."""
    a, b, c, al, be, ga = raw
    system = sg.crystal_system_str()
    hexagonal_axes = system in ("hexagonal", "trigonal") and sg.ext != "R"
    if system == "cubic":
        b = b or a
        c = c or a
    elif system == "tetragonal" or hexagonal_axes:
        b = b or a
    if system in ("cubic", "tetragonal", "orthorhombic"):
        al, be, ga = al or 90.0, be or 90.0, ga or 90.0
    elif hexagonal_axes:
        al, be, ga = al or 90.0, be or 90.0, ga or 120.0
    elif system == "monoclinic":
        axis = sg.monoclinic_unique_axis()
        al = al or (None if axis == "a" else 90.0)
        be = be or (None if axis == "b" else 90.0)
        ga = ga or (None if axis == "c" else 90.0)
    cell = (a, b, c, al, be, ga)
    still = [t for t, v in zip(_CELL_TAGS, cell) if v is None]
    if still:
        raise CifError(f"{fname}: the cell lacks {', '.join(still)}, which the {system} system does not fix.")
    notes.append(f"The file leaves out {', '.join(t.replace('_cell_', '') for t in missing)}; "
                 f"filled in from the {system} system of {sg.xhm()}.")
    return cell


def _from_number(b, fname, notes):
    """The space group from its International Tables number alone, when the file gives nothing else.

    Accepted only when the number has a single setting (gemmi's table), because the number does not
    say which axes or origin a file used; otherwise refused, so that hkl are never silently wrong."""
    for tag in ("_space_group_IT_number", "_symmetry_Int_Tables_number"):
        v = b.find_value(tag)
        if v is None:
            continue
        try:
            n = int(float(gemmi.cif.as_string(v).strip()))
        except ValueError:
            continue
        settings = [g for g in gemmi.spacegroup_table() if g.number == n]
        if len(settings) == 1:
            notes.append(f"The file gives only the space-group number ({n}); {settings[0].xhm()} is its only "
                         "setting.")
            return settings[0]
        if settings:
            raise CifError(f"{fname}: the file gives only the space-group number ({n}), which has "
                           f"{len(settings)} settings; add the Hermann–Mauguin symbol or the symmetry operators.")
    return None


def phase_from_spec(spec: dict) -> Phase:
    """A phase from a settings entry: {"cif": path[, "block", "name", "cell"]} or {"cell": [...], "space_group": ...}.
    With a CIF, "cell" replaces the file's cell and keeps its atoms and space group."""
    try:
        if spec.get("cif"):
            return phase_from_cif(spec["cif"], block=spec.get("block"), name=spec.get("name"), cell=spec.get("cell"))
        return phase_from_cell(spec["cell"], spec["space_group"], name=spec.get("name"))
    except CifError:
        raise
    except (KeyError, TypeError, ValueError, OSError) as e:
        raise CifError(f"Phase {spec!r} not usable ({type(e).__name__}: {e}).") from e
