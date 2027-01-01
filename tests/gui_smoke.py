"""Offscreen GUI smoke test: QT_QPA_PLATFORM=offscreen python tests/gui_smoke.py [outdir]"""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
# a Windows console or CI log may use cp1252, which has no Λ or ⟨⟩
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
from PySide6.QtWidgets import QApplication, QMessageBox
from PySide6.QtCore import Qt
from longstone.gui.app import MainWindow, PlotTab
from longstone.io import load_pattern
from longstone.pipeline import run_analysis

out = sys.argv[1] if len(sys.argv) > 1 else None
ex = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "examples")
app = QApplication.instance() or QApplication([])
QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.No)
w = MainWindow(); w.show()
w._load_profile_file(os.path.join(ex, "SYNTHETIC_LaB6_profile.json"))
w._load_pattern_file(os.path.join(ex, "SYNTHETIC_CeO2_Lvol34nm_strain0.106pc.xy"))
w._refresh_all()
# run analysis through the worker thread, as the user would
w.analyse()
t0 = time.time()
while w._thread is not None and time.time() - t0 < 120:
    app.processEvents(); time.sleep(0.02)
assert w.result is not None, "analysis did not complete"
print("headline:", w.result.interpretation.headline)
print("table rows:", w.table.rowCount())
# untick first peak and add an hkl label -> re-run
w.table.item(0, 0).setCheckState(Qt.Unchecked)
w.table.item(1, 2).setText("200")
w._rerun()
assert not w.result.peaks[0].use and w.result.peaks[1].hkl == "200"
print("after untick:", w.result.interpretation.headline)
assert len(w.peak_choices) == 2, w.peak_choices
# ticking a peak back to what the analysis decided is not a choice
w.table.item(2, 0).setCheckState(Qt.Unchecked); w.table.item(2, 0).setCheckState(Qt.Checked)
assert len(w.peak_choices) == 2, w.peak_choices
w._rerun_timer.stop(); w._rerun()
# Analyse again (as a settings change asks for): the untick and the label are kept (#75)
w.analyse()
t0 = time.time()
while w._thread is not None and time.time() - t0 < 120:
    app.processEvents(); time.sleep(0.02)
assert not w.result.peaks[0].use and w.result.peaks[1].hkl == "200", "Analyse undid the choices made by hand"
assert w.table.item(0, 0).checkState() == Qt.Unchecked and "made by hand" in w.statusBar().currentMessage()
w.copy_methods_text()
assert QApplication.clipboard().text().startswith("Crystallite size and microstrain were determined"), "methods text not copied"
assert "Methods text" in w.txt_result.toPlainText()
# verdict above the headline, tooltips on every tab, keyboard and table stepping
assert w.result.interpretation.verdict and w.result.interpretation.verdict in w.strip_chip.toolTip()
assert w.result.interpretation.headline not in w.txt_result.toPlainText(), "the headline is repeated in the details"
assert not w.btn_open_results.isVisible(), "'Open results' shown on the Results tab"
assert all(w.tabs.tabToolTip(i) for i in range(w.tabs.count())), "a tab has no tooltip"
assert [w.tabs.tabText(i).split(" (")[0] for i in range(w.tabs.count())] == [
    "Reflections", "Results", "Pattern", "Methods", "Faults", "Instrument", "Record"]
assert w.current_view() == "Results", "Results is not the tab shown"
for name, view in w.views.items():
    g = w._tabs_of(view)
    assert g.tabToolTip(g.indexOf(view)), f"{name} has no tooltip"
    w.show_view(name); app.processEvents()
    assert w.current_view() == name and view.isVisible(), f"{name} cannot be shown"
    if name in w.plot_tabs:
        assert w.plot_tabs[name].fig.axes, f"{name} was not drawn when opened"
# every plot saves as a printed figure, with the zoom on screen; bad names and folders are handled
import tempfile
from PySide6.QtWidgets import QDialog, QFileDialog, QMessageBox
from longstone.gui import figure_dialog
from longstone.gui.theme import THEMES
_keep = figure_dialog.FigureDialog.exec, QFileDialog.getSaveFileName, QMessageBox.warning, QMessageBox.information
figure_dialog.FigureDialog.exec = lambda self: QDialog.Accepted
said = []
QMessageBox.warning = staticmethod(lambda *a: said.append(a[2]))
QMessageBox.information = staticmethod(lambda *a: said.append(a[2]))
with tempfile.TemporaryDirectory() as tmp:
    for name in w.plot_tabs:
        w.show_view(name); app.processEvents()
        target = os.path.join(tmp, f"run 0.5 {name}".replace(" ", "_"))       # a dot that is not an ending
        QFileDialog.getSaveFileName = staticmethod(lambda *a, t=target, **k: (t, ""))
        n = len(said)
        w.save_figure()
        assert os.path.exists(target + ".pdf") == w.can_print(name), name
        assert (len(said) > n) != w.can_print(name), name
    w.show_view("Williamson-Hall"); app.processEvents()
    w.plot_tabs["Williamson-Hall"].fig.axes[0].set_xlim(0.5, 2.5)
    assert w.printed_figure("Williamson-Hall", "rsc").axes[0].get_xlim() == (0.5, 2.5), "the zoom was not kept"
    w.plot_tabs["Williamson-Hall"].redraw()
    QFileDialog.getSaveFileName = staticmethod(lambda *a, **k: (os.path.join(tmp, "no such folder", "x.pdf"), ""))
    w.save_figure()
    assert "Could not save" in said[-1]
figure_dialog.FigureDialog.exec, QFileDialog.getSaveFileName, QMessageBox.warning, QMessageBox.information = _keep
theme = w.theme
for name in THEMES:
    w.act_themes[name].trigger(); app.processEvents()
    assert w.theme == name and w.act_themes[name].isChecked()
w.apply_theme(theme)
assert "Assumes" in w.group_methods.tabToolTip(w.group_methods.indexOf(w.views["Voigt W-H"]))
assert w.group_methods.tabText(0) == "Comparison"
w.show_view("Monshi"); w.show_view("Results"); w.tabs.setCurrentWidget(w.group_methods); app.processEvents()
assert w.current_view() == "Monshi", "a group did not stay on the view last used"
w.peak_index = 0
w._step_peak(1, show=True)
assert w.peak_index == 1 and w.current_view() == "Peak" and w.table.currentRow() == 1
w.table.setCurrentCell(3, 1); app.processEvents()
assert w.peak_index == 3, "moving through the table did not move the Peak tab"
for ax in w.plot_tabs["Pattern"].fig.axes:
    assert "(" not in ax.get_xlabel() or "/" in ax.get_xlabel(), ax.get_xlabel()
# residuals in σ on a fixed ±5σ axis, widened on request (#74)
w.show_view("Pattern"); app.processEvents()
ylims = [ax.get_ylim() for ax in w.plot_tabs["Pattern"].fig.axes if "σ" in ax.get_ylabel()]
assert ylims and abs(ylims[0][1] - 5.0) < 1e-9 and abs(ylims[0][0] + 5.0) < 1e-9, f"residual axis {ylims}"
was = w.act_resid.isChecked()
w.act_resid.setChecked(True); app.processEvents()
assert w._resid_args()["fit_axis"] is True
w.act_resid.setChecked(was); app.processEvents()
# the instrument card: Load… and New from standard…, the standard and optics note in a dialog (#74)
assert w.dlg_cal is not None and not w.dlg_cal.isVisible() and w.cmb_standard.count() > 0
w._prepare_new_profile()
assert "Kα" in w.lbl_cal_radiation.text() and "Ka," not in w.lbl_cal_radiation.text()
if out:
    os.makedirs(out, exist_ok=True)
    w._prepare_new_profile()
    w.dlg_cal.resize(560, 260); w.dlg_cal.show(); app.processEvents()
    w.dlg_cal.grab().save(os.path.join(out, "new_profile_dialog.png")); w.dlg_cal.hide()
for i, name in enumerate(w.views):
    w.show_view(name); app.processEvents()
    if out:
        os.makedirs(out, exist_ok=True)
        w.grab().save(os.path.join(out, f"tab_{i:02d}_{name.replace(' ', '_')}.png"))
w.cmb_size.setCurrentText("Sphere diameter (K = 4/3)"); w._rerun()
print("sphere:", w.result.interpretation.headline)
w.cmb_size.setCurrentIndex(0)

# ---- 4.2: themes, the phases dialog and a stacking analysis through the results dashboard
import tempfile
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import synth
from longstone.gui.panels import PhasesDialog, soft

w.apply_theme("light"); app.processEvents()
from longstone.gui.theme import THEMES
assert w.theme == "light" and THEMES["light"]["page"] in app.styleSheet() and THEMES["dark"]["band"] not in app.styleSheet()
if out:
    w.grab().save(os.path.join(out, "theme_light.png"))
w.apply_theme("dark"); app.processEvents()
assert w.theme == "dark"

P3 = {"cell": [2.89, 2.89, 16.8, 90, 90, 120], "space_group": "R -3 m", "name": "P3"}
d = PhasesDialog([P3], [[60.0, 62.0]], ["an impurity line"], "auto", "total")
d._try_add({"cell": [3.25, 3.25, 5.2, 90, 90, 90], "space_group": "P 63 m c", "name": "bad"})
assert d.alert_box.isVisibleTo(d) and "not added" in d.alert.text(), "a wrong cell was not refused visibly"
phases, ranges, reasons, stacking, breadth = d.values()
assert len(phases) == 1 and ranges == [[60.0, 62.0]] and reasons == ["an impurity line"] and stacking == "auto"
assert not d.cell_form.isVisibleTo(d), "the cell form is open when nothing asked for it"
if out:
    d.resize(1100, 760); d.show(); app.processEvents(); d.grab().save(os.path.join(out, "phases_dialog.png"))
d.close()
# no phase: a plain statement instead of an empty list (#74)
d = PhasesDialog([], [], [], "none", "total")
assert d.empty.isVisibleTo(d) and not d.list.isVisibleTo(d) and not d.list_buttons.isVisibleTo(d)
if out:
    d.resize(1100, 760); d.show(); app.processEvents(); d.grab().save(os.path.join(out, "phases_dialog_empty.png"))
# a CIF whose cell does not fit its space group: refused, with its cell and space group offered in the form
cif_dir = tempfile.mkdtemp()
src = open(os.path.join(os.path.dirname(ex), "validation", "srm1979_ZnO_15nm.cif")).read()
bad_cif = os.path.join(cif_dir, "ZnO_gamma90.cif")
with open(bad_cif, "w") as fh:
    fh.write(src.replace("_cell_angle_gamma                 120", "_cell_angle_gamma                 90"))
d._try_add({"cif": bad_cif})
assert "not added" in d.alert.text() and d.cell_form.isVisibleTo(d), "a refused CIF did not open the form"
assert d.ed_sg.text() == "P 63 m c" and abs(d.cell[5].value() - 90) < 1e-9 and d.ed_name.text() == "ZnO_gamma90"
if out:
    d.grab().save(os.path.join(out, "phases_dialog_refused.png"))
d.cell[5].setValue(120); d._add_cell()
assert len(d.phases) == 1 and d.phases[0].get("cif") == bad_cif and d.phases[0]["cell"][5] == 120, d.phases
from longstone.cif import phase_from_spec
assert phase_from_spec(d.phases[0]).small is not None, "the corrected CIF lost its atoms"
if out:
    d.grab().save(os.path.join(out, "phases_dialog_added.png"))
d.close()

t, y, _ = synth.layered_pattern(P3["cell"], "R -3 m", Lc=20, Lab=40, B_rod=0.02, seed=2, tt=np.arange(10, 125, 0.02))
tmp = os.path.join(tempfile.mkdtemp(), "SYNTHETIC_P3_faulted.xy")
np.savetxt(tmp, np.column_stack([t, y]), fmt="%.4f")
w._load_pattern_file(tmp)
w._load_profile_file(os.path.join(ex, "SYNTHETIC_LaB6_profile.json"))
w.phases, w.ranges, w.range_reasons, w.stacking, w.stacking_breadth = [P3], [], [], "auto", "total"
w._refresh_all()
assert "Stacking analysis" in w.lbl_phases.text()
w.analyse()
t0 = time.time()
while w._thread is not None and time.time() - t0 < 300:
    app.processEvents(); time.sleep(0.02)
st = w.result.stacking
assert st is not None and st.faults is not None and st.faults.verdict_key, "no stacking verdict"
print("stacking:", st.faults.verdict_key, "|", w.result.interpretation.headline[:160])
rv = w.results_view
assert rv.tiles.count() >= 4, "the results dashboard has no tiles"
assert rv.fam.horizontalHeaderItem(3).text().startswith("Williamson"), "families table columns"
assert "Reflection families" not in w.txt_result.toPlainText(), "the families table is shown twice"
assert "Control lines" in rv.tests.text() or "control" in rv.tests.text().lower()
assert any(w.table.item(r, 4) and w.table.item(r, 4).text() for r in range(w.table.rowCount())), "no families in table"
# an edit re-runs the fault analysis off the GUI thread, and the table and dashboard follow
n_used = sum(p.use for p in w.result.peaks)
w.table.item(3, 0).setCheckState(Qt.Unchecked)       # starts the 250 ms re-run timer, as a click does
t0 = time.time()
while (w._rerun_timer.isActive() or w._thread is not None or getattr(w, "_rerun_pending", False)) \
        and time.time() - t0 < 300:
    app.processEvents(); time.sleep(0.02)
assert sum(p.use for p in w.result.peaks) == n_used - 1 and w.result.stacking is not None, "rerun lost"
# a 2θ limit typed by hand applies it; monochromatic radiation from a file has no Kα2 to fit
w._setting_range = False
w.chk_range.setChecked(False); w.sp_tmax.setValue(100.0); assert w.chk_range.isChecked(), "typed limit not applied"
w.pattern.wavelength = {"ka1": 0.041419, "ka2": 0.041419, "ratio": 0.0}
w.cmb_wl.setCurrentText("From file"); w._show_file_wavelength()
assert not w.chk_doublet.isChecked() and not w.chk_doublet.isEnabled() and abs(w.sp_ka1.value() - 0.041419) < 1e-9
w.cmb_wl.setCurrentText("Cu Ka"); assert w.chk_doublet.isEnabled()
w.chk_range.setChecked(False)
# long names wrap or elide instead of widening the window
long = "x" * 180 + ".xy"
w.lbl_title.setText(long); w.lbl_sample.setText(soft(long)); app.processEvents()
assert w.minimumSizeHint().width() < 2000, f"window minimum width {w.minimumSizeHint().width()}"
if out:
    for name in ("Results", "Faults", "Pattern"):
        w.show_view(name); app.processEvents()
        w.grab().save(os.path.join(out, f"stacking_{name}.png"))
    w.show_view("Reflections"); app.processEvents()
    w.grab().save(os.path.join(out, "stacking_Reflections.png"))
# the guide: every tab has a section, F1 opens it beside the results (#77)
from longstone.gui.app import TAB_HELP
w.show_guide("contents")
assert w.dock_guide.isVisible() and w.guide.available(), "the guide did not open"
missing = [t for t in TAB_HELP.values() if t not in w.guide.anchors]
assert not missing, f"tabs with no section in the guide: {missing}"
assert set(w.views) == set(TAB_HELP), "a view has no guide entry"
w.show_view("Williamson-Hall"); app.processEvents()
w.explain_tab(); app.processEvents()
assert w.guide.source_anchor() == "tab-wh" and w.guide.view.source().fileName() == w.guide.anchors["tab-wh"]
assert "Williamson" in w.guide.view.toPlainText()
if out:
    w.resize(1700, 950); app.processEvents()
    w.grab().save(os.path.join(out, "guide_wh.png"))
    for anchor in ("tab-instrument", "worked-311", "family-fit"):
        w.show_guide(anchor); app.processEvents()
        w.dock_guide.grab().save(os.path.join(out, f"guide_{anchor}.png"))
w.dock_guide.hide()
# while an analysis runs, the pattern and profile stay as they were given to it (audit of 4.3.0)
first, second = os.path.join(ex, "SYNTHETIC_CeO2_Lvol34nm.xy"), os.path.join(ex, "SYNTHETIC_CeO2_Lvol34nm_strain0.106pc.xy")


def finish():
    t0 = time.time()
    while w._thread is not None and time.time() - t0 < 300:
        app.processEvents(); time.sleep(0.02)
    app.processEvents()


w.new_analysis(confirm=False)
w._load_pattern_file(first); w.analyse()
held = w.profile
w._load_pattern_file(second); w._load_profile_file(os.path.join(ex, "SYNTHETIC_LaB6_profile.json"))
assert "running" in w.statusBar().currentMessage(), "no word of why the file was not opened"
finish()
assert w.pattern.path == w.result.pattern.path == os.path.abspath(first), "another sample's name beside the result"
assert w.profile is held is w.result.profile
w._load_pattern_file(second)
assert w.pattern.path == os.path.abspath(second) and w.result is None, "loading stayed blocked after the analysis"
w.analyse(); finish()
stale = w.result
w.result = None
w._reran(stale)                                       # a re-run whose result was cleared changes nothing
assert w.result is None
# under a safety stop the tiles do not show the family fit's sizes or a fault probability
w._load_pattern_file(tmp)
w.phases, w.stacking = [P3], "auto"
w.cmb_wl.setCurrentText("Cu Ka"); w.chk_doublet.setChecked(False)
w.analyse(); finish()
assert w.result.interpretation.verdict_level == "critical" and w.result.stacking.fit_ok, "not the case this tests"
assert w.results_view.tiles.count() == 0, "sizes shown under a setup mismatch"
assert "Not reported" in w.strip_chip.text(), w.strip_chip.text()
w.chk_doublet.setChecked(True)
# a new analysis clears everything but the instrument profile
prof = w.profile
w.new_analysis(confirm=False)
assert w.result is None and w.pattern is None and not w.phases and w.stacking == "none" and w.profile is prof
assert w.table.rowCount() == 0 and not w.strip.isVisible() and not w.chk_range.isChecked()
# Help > Check for updates, with a stand-in for GitHub (tests/test_updates.py tests the checks themselves)
from longstone import updates
from longstone.gui.updates import UpdateDialog
asked = []


def wait_for(ready):
    t0 = time.time()
    while not ready() and time.time() - t0 < 20:
        app.processEvents(); time.sleep(0.01)
    assert ready(), "the update window did not get there: " + w.dlg_update.lbl.text()


def answer(rel):
    def f():
        asked.append(1)
        if isinstance(rel, Exception):
            raise rel
        return rel
    updates.check = f


assert w.dlg_update is None and not asked, "asked GitHub without being told to"
rel = updates.Release("99.1.0", updates.RELEASES_PAGE, "## New\n- A change\n\n![x](https://example.org/x.png)",
                      updates.ASSET_PREFIX + "x", "Longstone_99.1.0_Setup.exe", 80_000_000, "0" * 64)
answer(updates.UpdateError("GitHub could not be reached.")); w.check_for_updates(); d = w.dlg_update
wait_for(lambda: "could not be reached" in d.lbl.text()); assert d.btn_retry.isVisible() and not d.btn_update.isVisible()
answer(None); d.check(); wait_for(lambda: "no release" in d.lbl.text())
answer(updates.Release("0.9.0", updates.RELEASES_PAGE)); d.check(); wait_for(lambda: "up to date" in d.lbl.text()); assert not d.btn_update.isVisible()
answer(rel)
for how, button in (("pip", "btn_copy"), ("source", None), ("folder", None), ("installer", "btn_update")):
    updates.installed_as = lambda how=how: how
    d.check(); wait_for(lambda: "99.1.0 is available" in d.lbl.text())
    assert [b for b in ("btn_copy", "btn_update") if getattr(d, b).isVisible()] == ([button] if button else []), how
    if out:
        d.grab().save(os.path.join(out, f"update_{how}.png"))
answer(updates.Release("99.1.0", updates.RELEASES_PAGE)); d.check(); wait_for(lambda: "not on GitHub yet" in d.lbl.text())
assert not d.btn_update.isVisible() and d.btn_retry.isVisible()
answer(rel); d.check(); wait_for(lambda: d.btn_update.isVisible())
folder = tempfile.mkdtemp(prefix=updates.FOLDER_PREFIX); setup = os.path.join(folder, rel.installer_name)
open(setup, "wb").close()
updates.download = lambda r, progress, cancelled: (progress(40, 100), setup)[1]
d.btn_update.click(); wait_for(lambda: "ready to install" in d.lbl.text())
if out:
    d.grab().save(os.path.join(out, "update_ready.png"))
w.dlg_update.close(); assert not os.path.exists(setup), "an installer nobody ran was left behind"
folder = tempfile.mkdtemp(prefix=updates.FOLDER_PREFIX); setup = os.path.join(folder, rel.installer_name)
open(setup, "wb").close()
w.check_for_updates(); d = w.dlg_update; wait_for(lambda: d.btn_update.isVisible()); d.btn_update.click()
wait_for(lambda: "ready to install" in d.lbl.text())
w._thread = object(); QMessageBox.information = staticmethod(lambda *a, **k: None); d.btn_update.click()
assert w.isVisible() and not w.installer, "closed while an analysis was running"
w._thread = None; d.btn_update.click()
assert not w.isVisible() and w.installer == setup and os.path.exists(setup), "did not close to install"
updates.discard(setup)
print("GUI smoke test passed")

