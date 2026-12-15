"""Indexing (4.2): reading CIFs with their known faults repaired, listing lines, and assigning peaks."""
import os

import numpy as np
import pytest

from volva.cif import CifError, phase_from_cell, phase_from_cif, phase_from_spec
from volva.indexing import (AMBIGUOUS, COMPOSITE, EXCLUDED, SINGLE, UNINDEXED, hkl_label, index_peaks,
                            lines_for)

CU = 0.1540562

# An illustrative P3 layered oxide (R3m, obverse, hexagonal axes); round numbers, not a refined structure.
P3_OPS = ["x,y,z", "-y,x-y,z", "-x+y,-x,z", "-y,-x,z", "-x+y,y,z", "x,x-y,z"]


def _centred(ops, translations):
    out = list(ops)
    for t in translations:
        out += [",".join(c + s for c, s in zip(op.split(","), t)) for op in ops]
    return out


P3_OBVERSE = _centred(P3_OPS, [("+2/3", "+1/3", "+1/3"), ("+1/3", "+2/3", "+2/3")])
P3_REVERSE = _centred(P3_OPS, [("+1/3", "+2/3", "+1/3"), ("+2/3", "+1/3", "+2/3")])
P3_SITES = """loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
_atom_site_U_iso_or_equiv
Na1 Na 0 0 0.17 0.67 0.02
Ni1 Ni 0 0 0 0.33 0.01
Mn1 Mn 0 0 0 0.67 0.01
O1 O 0 0 0.39 1 0.01
O2 O 0 0 0.61 1 0.01
"""


def p3_cif(ops=P3_OBVERSE, hm="'R 3 m'", sites=P3_SITES, header="data_P3"):
    return (f"{header}\n_cell_length_a 2.89\n_cell_length_b 2.89\n_cell_length_c 16.8\n"
            "_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 120\n"
            f"_symmetry_space_group_name_H-M {hm}\nloop_\n_symmetry_equiv_pos_as_xyz\n"
            + "\n".join(f"'{o}'" for o in ops) + "\n" + sites)


def write(tmp_path, text, name="phase.cif", encoding="utf-8"):
    p = tmp_path / name
    p.write_bytes(text.encode(encoding))
    return str(p)


# ----------------------------------------------------------------- reading
def test_clean_file_reads_without_notes(tmp_path):
    ph = phase_from_cif(write(tmp_path, p3_cif()))
    assert ph.space_group == "R 3 m:H" and ph.has_atoms and ph.notes == []
    assert ph.cell[:3] == pytest.approx((2.89, 2.89, 16.8))


def test_global_block_first_and_duplicate_names(tmp_path):
    text = "data_global\n_publ_section_title 'A refinement'\n" + p3_cif(header="data_global")
    ph = phase_from_cif(write(tmp_path, text))
    assert ph.has_atoms
    assert any("data blocks" in n for n in ph.notes)
    assert any("repeated an earlier block" in n for n in ph.notes)


def test_quoted_numbers_in_atom_site_loop(tmp_path):
    ph = phase_from_cif(write(tmp_path, p3_cif(sites=P3_SITES.replace("O1 O 0 0 0.39", "O1 O '0' \"0\" '0.39'"))))
    assert all(np.isfinite([s.fract.x, s.fract.y, s.fract.z]).all() for s in ph.small.sites)
    assert any("Unquoted 3 number" in n for n in ph.notes)


def test_unquoted_space_group_name(tmp_path):
    ph = phase_from_cif(write(tmp_path, p3_cif(hm="R 3 m")))
    assert ph.space_group == "R 3 m:H"
    assert any("Quoted 1 space-group name" in n for n in ph.notes)


def test_data_header_with_a_space(tmp_path):
    ph = phase_from_cif(write(tmp_path, p3_cif(header="data_ P3")))
    assert ph.name == "P3" and any("space after 'data_'" in n for n in ph.notes)


def test_non_breaking_spaces_and_double_encoding(tmp_path):
    text = p3_cif().replace("data_P3\n", "data_P3\n_publ_author_name 'Smith,Â J. Q.'\n")
    ph = phase_from_cif(write(tmp_path, text))
    assert ph.has_atoms and any("ASCII" in n for n in ph.notes)


def test_loop_of_placeholders_is_dropped(tmp_path):
    text = p3_cif() + "loop_\n_geom_bond_atom_site_label_1\n_geom_bond_distance\n? ?\n? ?\n"
    ph = phase_from_cif(write(tmp_path, text))
    assert any("holding only" in n for n in ph.notes)


def test_reverse_setting_is_converted_to_obverse(tmp_path):
    """The same structure written in both settings gives the same lines. An atom on a general
    position (x, y, z) in the obverse setting is at (-x, -y, z) in the reverse one."""
    obv_sites = P3_SITES + "X1 Ni 0.1 0.2 0.3 0.05 0.01\n"
    rev_sites = P3_SITES + "X1 Ni 0.9 0.8 0.3 0.05 0.01\n"
    rev = phase_from_cif(write(tmp_path, p3_cif(ops=P3_REVERSE, sites=rev_sites), "rev.cif"))
    obv = phase_from_cif(write(tmp_path, p3_cif(sites=obv_sites), "obv.cif"))
    assert any("reverse to the obverse" in n for n in rev.notes)
    a = [(L.label, round(L.two_theta, 3), round(L.intensity, 2)) for L in lines_for(rev, CU, 10, 100)]
    b = [(L.label, round(L.two_theta, 3), round(L.intensity, 2)) for L in lines_for(obv, CU, 10, 100)]
    assert a == b


def test_operators_that_do_not_match_the_named_group(tmp_path):
    ph = phase_from_cif(write(tmp_path, p3_cif(ops=["x,y,z", "-x,-y,-z"], hm="'R 3 m'")))
    assert any("are not those of" in n for n in ph.notes)


def test_unreadable_files_raise(tmp_path):
    with pytest.raises(CifError):
        phase_from_cif(write(tmp_path, "data_x\n_cell_length_a 4\n"))           # no space group
    with pytest.raises(CifError):
        phase_from_cif(write(tmp_path, "data_x\n_journal_name 'J'\n"))           # no cell


def test_phase_from_cell_accepts_common_symbols():
    for s in ("R3m", "R 3 m", "160"):
        assert phase_from_cell([2.89, 2.89, 16.8, 90, 90, 120], s).space_group == "R 3 m:H"
    assert phase_from_spec({"cell": [4.177] * 3 + [90] * 3, "space_group": "Fm-3m"}).space_group == "F m -3 m"
    with pytest.raises(CifError):
        phase_from_cell([1, 1, 1, 90, 90, 90], "Q 9 z")
    with pytest.raises(CifError):
        phase_from_cell([1, 1, 90, 90, 90], "P1")


# ----------------------------------------------------------------- lines
def test_reflection_conditions_and_multiplicity(tmp_path):
    p3 = {L.label: L for L in lines_for(phase_from_cif(write(tmp_path, p3_cif())), CU, 10, 100)}
    for hkl in ("003", "101", "012", "015", "107", "018", "110", "113", "116", "202", "205"):
        assert hkl in p3                                       # -h + k + l = 3n
    assert "102" not in p3 and "100" not in p3
    assert max(L.intensity for L in p3.values()) == pytest.approx(100.0)
    nio = {L.label: L for L in lines_for(phase_from_cell([4.177] * 3 + [90] * 3, "Fm-3m"), CU, 10, 100)}
    assert set(nio) == {"111", "200", "220", "311", "222", "400"}
    assert nio["111"].multiplicity == 8 and nio["200"].multiplicity == 6 and nio["111"].intensity is None


def test_hkl_labels():
    assert hkl_label((1, 1, 3)) == "113"
    assert hkl_label((1, 0, 10)) == "1 0 10"
    assert hkl_label((-1, 0, 2)) == "-1 0 2"


# ----------------------------------------------------------------- assignment
def _peaks_at(lines, p=0.0, fwhm=0.6, sigma=0.003, extra=()):
    tt = [L.two_theta + p * np.cos(np.radians(L.two_theta / 2)) for L in lines]
    return [(t, sigma, fwhm) for t in tt] + [(t, sigma, fwhm) for t in extra]


def test_statuses_and_displacement(tmp_path):
    p3 = phase_from_cif(write(tmp_path, p3_cif()))
    nio = phase_from_cell([4.177] * 3 + [90] * 3, "Fm-3m", "NiO")
    want = {"003", "006", "101", "015", "107", "018", "110"}
    sel = [L for L in lines_for(p3, CU, 10, 100) if L.label in want]
    nio200 = [L for L in lines_for(nio, CU, 10, 100) if L.label == "200"]
    l012 = [L for L in lines_for(p3, CU, 10, 100) if L.label == "012"]
    l113 = [L for L in lines_for(p3, CU, 10, 100) if L.label == "113"]
    p0 = -0.02
    peaks = (_peaks_at(sel + nio200 + l012 + l113, p=p0)
             + [(29.0, 0.003, 0.5), (20.5, 0.003, 0.5)])        # an unindexed peak, one in an excluded range
    ix = index_peaks(peaks, [p3, nio], CU, (10, 100), excluded=[(20, 21)])
    st = {round(pk[0], 2): a for pk, a in zip(peaks, ix.assignments)}
    assert ix.displacement == pytest.approx(p0, abs=2e-3) and ix.n_displacement_lines >= 3
    for pk, a in zip(peaks[:len(sel)], ix.assignments[:len(sel)]):
        assert a.status == SINGLE and a.phase == p3.name
        assert abs(a.delta) < 1e-3
    a200 = ix.assignments[len(sel)]
    assert a200.status == SINGLE and a200.phase == "NiO"
    a012, a113 = ix.assignments[len(sel) + 1], ix.assignments[len(sel) + 2]
    assert a012.status == AMBIGUOUS and "NiO 111" in a012.label
    assert a113.status == COMPOSITE and {c["hkl"] for c in a113.components} >= {"113", "1 0 10"}
    assert st[29.0].status == UNINDEXED and st[20.5].status == EXCLUDED


def test_resolved_neighbours_are_not_composites():
    """Two lines 0.8 FWHM apart that were fitted as two peaks each belong to their own peak."""
    ph = phase_from_cell([4.0, 4.0, 4.05, 90, 90, 90], "P4/mmm")    # 001 and 100 are 0.28 degrees apart
    L = lines_for(ph, CU, 10, 80)
    a, b = L[0].two_theta, L[1].two_theta
    assert L[2].two_theta - b > 20 * (b - a)
    fw = (b - a) / 0.8
    ix = index_peaks([(a, 0.002, fw), (b, 0.002, fw)], [ph], CU, (10, 80))
    assert [x.status for x in ix.assignments] == [SINGLE, SINGLE]


def test_no_displacement_from_too_few_lines():
    ph = phase_from_cell([4.177] * 3 + [90] * 3, "Fm-3m")
    L = lines_for(ph, CU, 10, 100)
    ix = index_peaks(_peaks_at(L[:2], p=-0.05), [ph], CU, (10, 100))
    assert ix.displacement == 0.0 and ix.n_displacement_lines == 2
    assert any("No displacement correction" in n for n in ix.notes)
