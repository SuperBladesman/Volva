"""The guide (#77): the committed pages match their sources, and its numbers match a fresh analysis."""
import json
import os
import re
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "tools"))
VALUES = os.path.join(ROOT, "docs", "guide", "values.json")
NUM = re.compile(r"[−-]?\d+(?:\.\d+)?")


def _close(a: str, b: str) -> bool:
    """Two printed values agree if their words match and every number differs by at most one unit in its last
    printed digit, or 0.2 % (Monte Carlo and fits can differ in the last digit between platforms)."""
    if NUM.sub("#", a) != NUM.sub("#", b):
        return False
    for x, y in zip(NUM.findall(a), NUM.findall(b)):
        fx, fy = float(x.replace("−", "-")), float(y.replace("−", "-"))
        unit = 10 ** -len(x.split(".")[1]) if "." in x else 1
        if abs(fx - fy) > max(unit, 2e-3 * abs(fx)) + 1e-12:
            return False
    return True


def test_guide_matches_its_sources():
    pytest.importorskip("markdown")
    import build_guide
    diffs = build_guide.check()
    assert not diffs, "run python tools/build_guide.py: " + ", ".join(os.path.relpath(p, ROOT) for p in diffs)


def test_every_page_and_anchor_is_there():
    with open(os.path.join(ROOT, "volva", "guide", "anchors.json"), encoding="utf-8") as f:
        anchors = json.load(f)
    assert "contents" in anchors
    for page in set(anchors.values()):
        assert os.path.exists(os.path.join(ROOT, "volva", "guide", page)), page
    for html in os.listdir(os.path.join(ROOT, "volva", "guide")):
        if html.endswith(".html"):
            text = open(os.path.join(ROOT, "volva", "guide", html), encoding="utf-8").read()
            for src in re.findall(r"src=['\"]((?:eq|fig)/[^'\"]+)['\"]", text):
                assert os.path.exists(os.path.join(ROOT, "volva", "guide", src)), f"{html}: {src}"
            for page, frag in re.findall(r"href=\"([0-9A-Za-z_-]+\.html)#([^\"]+)\"", text):
                assert anchors.get(frag) == page, f"{html}: link to {page}#{frag}, which is not there"


def test_numbers_match_a_fresh_analysis():
    import guide_values
    with open(VALUES, encoding="utf-8") as f:
        stored = json.load(f)
    fresh = guide_values.compute_values(*guide_values.analyses())
    assert set(fresh) == set(stored), set(fresh) ^ set(stored)
    bad = {k: (stored[k], fresh[k]) for k in stored if not _close(stored[k], fresh[k])}
    assert not bad, f"run python tools/build_guide.py --values: {bad}"
