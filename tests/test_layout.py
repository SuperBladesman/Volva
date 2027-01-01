"""The window as it opens, on screens of several sizes: nothing below the edge or cut off at the side."""
import json
import os
import subprocess
import sys

import pytest

SCRIPT = """
import json
from PySide6.QtWidgets import QApplication
app = QApplication([])
from longstone.gui.app import MainWindow
font = app.font(); font.setPointSizeF(POINTS); app.setFont(font)
w = MainWindow()
w.lbl_profile.setText("APS 11-BM nominal (GSAS-II default)<br>Nominal parameters (no calibration pattern), 1–50°, "
                      "created 2026-12-16<br>GSAS-II defaultIparms.py, APS 30keV 11BM; not a run-specific calibration.")
w.show()
def settle():
    for _ in range(30):
        app.processEvents()
settle()
def state():
    content = w.rail_content
    return {"right": w.geometry().right(), "bottom": w.geometry().bottom(), "maximised": w.isMaximized(),
            "run_bottom": w.btn_run.mapToGlobal(w.btn_run.rect().bottomLeft()).y(),
            "needs": content.minimumSizeHint().width(), "shown": w.rail_scroll.viewport().width(),
            "run_right": w.btn_run.mapTo(w.rail, w.btn_run.rect().topRight()).x(), "rail": w.rail.width(),
            "tabs": sum(w.tabs.tabBar().tabRect(i).width() for i in range(w.tabs.count())),
            "tabs_room": w.tabs.width() - w.btn_help.width()}
out = [state()]
w.apply_theme("light"); settle(); out.append(state())
print("RESULT" + json.dumps(out))
"""


@pytest.mark.skipif(not sys.platform.startswith("linux"), reason="needs Qt's make-believe screens")
@pytest.mark.parametrize("width, height, points, maximised", [
    (1536, 816, 9, True),          # 1920 × 1080 scaled to 125 %, less the taskbar
    (1366, 728, 9, True), (1280, 680, 10, True), (1536, 816, 13, True), (1920, 1040, 9, False), (2560, 1400, 9, False)])
def test_the_window_fits_the_screen(tmp_path, width, height, points, maximised):
    pytest.importorskip("PySide6.QtWidgets")
    screens = tmp_path / "screens.json"
    screens.write_text(json.dumps({"screens": [{"name": "s", "x": 0, "y": 0, "width": width, "height": height,
                                                "logicalDpi": 96, "logicalBaseDpi": 96, "dpr": 1}]}))
    env = {**os.environ, "QT_QPA_PLATFORM": f"offscreen:configfile={screens}", "XDG_CONFIG_HOME": str(tmp_path)}
    run = subprocess.run([sys.executable, "-c", SCRIPT.replace("POINTS", str(points))], env=env, capture_output=True,
                         text=True, timeout=180)
    assert "RESULT" in run.stdout, run.stderr
    for s in json.loads(run.stdout.split("RESULT")[1]):
        assert s["right"] < width and s["bottom"] < height, s
        assert s["run_bottom"] < height, "the Analyse button is below the edge of the screen"
        assert s["shown"] >= s["needs"], "the steps are cut off at the side"
        assert s["tabs"] <= s["tabs_room"], "the main tabs do not fit in their row"
        assert s["run_right"] <= s["rail"] and s["maximised"] is maximised, s
