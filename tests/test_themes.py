"""Every colour scheme of the window: complete, readable, and remembered."""

import pytest

pytest.importorskip("PySide6")
from longstone.gui.theme import DARK, LEVEL_TEXT, THEME_NAMES, THEMES, stylesheet  # noqa: E402

from test_figures import _contrast  # noqa: E402


@pytest.mark.parametrize("name", list(THEMES))
def test_contrast(name):
    t = THEMES[name]
    assert set(t) == set(DARK) and name in THEME_NAMES
    for fg in ("text", "body", "label", "quiet"):
        for bg in ("page", "band", "card", "input"):
            assert _contrast(t[fg], t[bg]) >= (7 if name == "contrast" else 4.5), (fg, bg)
    for bg in ("selection", "info_bg"):
        assert _contrast(t["text"], t[bg]) >= 4.5, bg
    for k in ("pass", "flag", "fail"):
        assert _contrast(t[k + "_fg"], t[k + "_bg"]) >= 4.5, k
    assert _contrast(t["on_accent"], t["accent"]) >= 4.5
    assert _contrast(t["accent"], t["page"]) >= 3
    for c in LEVEL_TEXT[name].values():
        assert _contrast(c, t["page"]) >= 4.5 and _contrast(c, t["card"]) >= 4.5
    assert "{" in stylesheet(name)
