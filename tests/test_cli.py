"""The command line runs end to end, including where the output encoding is not UTF-8."""
import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples"


@pytest.mark.parametrize("encoding", ["utf-8", "cp1252"])
def test_calibrate_and_analyse(tmp_path, encoding):
    """cp1252 is what Windows gives a pipe or a file; →, ≈ and η must not crash it."""
    env = dict(os.environ, PYTHONIOENCODING=encoding, PYTHONPATH=str(ROOT), MPLBACKEND="Agg")
    run = lambda *a: subprocess.run([sys.executable, "-m", "volva", *a], cwd=tmp_path, env=env,
                                    capture_output=True, timeout=300)
    cal = run("calibrate", str(EX / "SYNTHETIC_LaB6_standard.xy"), "-o", "profile.json")
    assert cal.returncode == 0, cal.stderr.decode("utf-8", "replace")
    ana = run("analyse", str(EX / "SYNTHETIC_CeO2_Lvol34nm.xy"), "--profile", "profile.json", "-o", "out")
    assert ana.returncode == 0, ana.stderr.decode("utf-8", "replace")
    assert (tmp_path / "out" / "SYNTHETIC_CeO2_Lvol34nm_report.txt").stat().st_size > 0
    assert "L_vol = 33.9" in ana.stdout.decode("utf-8")


def test_analyse_with_a_cell_and_an_excluded_range(tmp_path):
    """--cell/--space-group index the peaks; the methods text lists the reflections used by hkl."""
    env = dict(os.environ, PYTHONIOENCODING="utf-8", PYTHONPATH=str(ROOT), MPLBACKEND="Agg")
    run = lambda *a: subprocess.run([sys.executable, "-m", "volva", *a], cwd=tmp_path, env=env,  # noqa: E731
                                    capture_output=True, timeout=300)
    ana = run("analyse", str(EX / "SYNTHETIC_CeO2_Lvol34nm.xy"), "--profile", str(EX / "SYNTHETIC_LaB6_profile.json"),
              "--cell", "5.411 5.411 5.411 90 90 90", "--space-group", "Fm-3m", "--phase-name", "CeO2",
              "--exclude", "27-30", "-o", "out", "--no-figures")
    assert ana.returncode == 0, ana.stderr.decode("utf-8", "replace")
    methods = (tmp_path / "out" / "SYNTHETIC_CeO2_Lvol34nm_methods.txt").read_text(encoding="utf-8")
    assert "indexed against CeO2" in methods and "the CeO2 reflections 200, 220" in methods
    assert "in an excluded range" in methods                      # CeO2 111 at 28.5 degrees
    report = (tmp_path / "out" / "SYNTHETIC_CeO2_Lvol34nm_report.txt").read_text(encoding="utf-8")
    assert "INDEXING" in report


def test_phase_order_follows_the_command_line(tmp_path):
    """--cell given before --cif makes the cell's phase the one analysed; --space-group needs --cell."""
    env = dict(os.environ, PYTHONIOENCODING="utf-8", PYTHONPATH=str(ROOT), MPLBACKEND="Agg")
    run = lambda *a: subprocess.run([sys.executable, "-m", "volva", *a], cwd=tmp_path, env=env,  # noqa: E731
                                    capture_output=True, timeout=300)
    (tmp_path / "nio.cif").write_text(
        "data_NiO\n_cell_length_a 4.177\n_cell_length_b 4.177\n_cell_length_c 4.177\n_cell_angle_alpha 90\n"
        "_cell_angle_beta 90\n_cell_angle_gamma 90\n_symmetry_space_group_name_H-M 'F m -3 m'\n", encoding="utf-8")
    ana = run("analyse", str(EX / "SYNTHETIC_CeO2_Lvol34nm.xy"), "--profile", str(EX / "SYNTHETIC_LaB6_profile.json"),
              "--cell", "5.411 5.411 5.411 90 90 90", "--space-group", "Fm-3m", "--phase-name", "CeO2",
              "--cif", "nio.cif", "-o", "out", "--no-figures")
    assert ana.returncode == 0, ana.stderr.decode("utf-8", "replace")
    methods = (tmp_path / "out" / "SYNTHETIC_CeO2_Lvol34nm_methods.txt").read_text(encoding="utf-8")
    assert "indexed against CeO2 (from its cell" in methods and "the CeO2 reflections" in methods
    bad = run("analyse", str(EX / "SYNTHETIC_CeO2_Lvol34nm.xy"), "--space-group", "Fm-3m", "-o", "out2")
    assert bad.returncode != 0 and b"go with --cell" in bad.stderr
    missing = run("analyse", str(EX / "SYNTHETIC_CeO2_Lvol34nm.xy"), "--cif", "no_such.cif", "-o", "out3")
    assert missing.returncode == 2 and b"Phase not read" in missing.stderr


def test_usage_names_volva_cli(capsys):
    """#26: the command-line help names the installed command, volva-cli (volva starts the app)."""
    import pytest as _pytest
    from volva import cli
    with _pytest.raises(SystemExit):
        cli.main(["--help"])
    assert capsys.readouterr().out.startswith("usage: volva-cli")
