"""Faults found in the code audit of 4.3.0. Each test fails on 4.3.0, except the controls: a matched setup, adjoining
scans and "K-Alpha 1", which were right and must stay so."""
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

import synth
from conftest import sample
from volva import constants as C
from volva.instrument import calibrate_from_standard
from volva.io import LoadError, Pattern, load_pattern
from volva.pipeline import AnalysisSettings, rerun_methods, run_analysis
from volva.report import methods_text, provenance, text_report

ROOT = Path(__file__).resolve().parents[1]
P3 = {"cell": [2.89, 2.89, 16.8, 90, 90, 120], "space_group": "R 3 m", "name": "P3"}


# ------------------------------------------------------------------ the safety stops outrank the fault verdict
@pytest.fixture(scope="module")
def faulted():
    t, y, _ = synth.layered_pattern(P3["cell"], "R 3 m", Lc=30, Lab=50, B_rod=0.03, seed=2)
    return Pattern(t, y, path="p3.xy")


def _stack(pattern, prof, **kw):
    return run_analysis(pattern, prof, AnalysisSettings(phases=[P3], stacking="auto", mc_samples=200, **kw))


def test_the_faulted_pattern_is_read_as_faulted_when_the_setup_matches(faulted, profile):
    r = _stack(faulted, profile)
    assert r.stacking.faults.assessed and r.stacking.faults.verdict_key == "faulted"
    assert r.interpretation.verdict == "Faulted"


def _stopped(r):
    fr, it = r.stacking.faults, r.interpretation
    assert not fr.assessed and fr.verdict_key == "not assessed" and fr.reason
    assert not fr.probabilities and not np.isfinite(fr.Lambda_c)
    assert it.verdict_level == "critical" and it.headline_method != "family fit"
    assert not any("Sizes come from the family fit" in f.text for f in it.findings)
    assert "growth" not in it.headline and "twin probability" not in text_report(r)


def test_a_setup_mismatch_outranks_the_fault_verdict(faulted, profile):
    r = _stack(faulted, profile, doublet=False)
    _stopped(r)
    assert r.interpretation.headline.startswith("UNRELIABLE")
    assert not np.isfinite(r.interpretation.headline_size)
    rerun_methods(r)
    _stopped(r)


def test_no_instrument_profile_outranks_the_fault_verdict(faulted):
    r = _stack(faulted, None)
    _stopped(r)
    assert r.interpretation.verdict == "Lower bound only: no instrument profile"


def test_nothing_is_quoted_after_a_setup_mismatch(profile):
    r = run_analysis(sample(30, seed=3), profile, AnalysisSettings(doublet=False, mc_samples=200))
    it = r.interpretation
    assert it.headline.startswith("UNRELIABLE")
    assert not np.isfinite([it.headline_size, it.headline_size_err, it.headline_strain, it.headline_strain_err]).any()
    assert "Values quoted" not in methods_text(r)


# ------------------------------------------------------------------ XRDML
def _scan(counts, lo=20.0, hi=60.0, tag="counts", extra="", time=1.0):
    return (f'<scan><dataPoints><positions axis="2Theta" unit="deg"><startPosition>{lo}</startPosition>'
            f'<endPosition>{hi}</endPosition></positions><commonCountingTime unit="seconds">{time}</commonCountingTime>'
            f'{extra}<{tag} unit="counts">{" ".join(f"{v:.0f}" for v in counts)}</{tag}></dataPoints></scan>')


def _xrdml(tmp_path, *scans):
    p = tmp_path / "s.xrdml"
    p.write_text('<xrdMeasurements xmlns="http://www.xrdml.com/XRDMeasurement/2.1"><xrdMeasurement>'
                 '<usedWavelength intended="K-Alpha 1"><kAlpha1>1.5405980</kAlpha1><kAlpha2>1.5444260</kAlpha2>'
                 "<ratioKAlpha2KAlpha1>0.5</ratioKAlpha2KAlpha1></usedWavelength>" + "".join(scans)
                 + "</xrdMeasurement></xrdMeasurements>", encoding="utf-8")
    return load_pattern(str(p))


def test_repeat_scans_are_added_and_said_to_be(tmp_path):
    p = _xrdml(tmp_path, _scan(np.full(2001, 100)), _scan(np.full(2001, 900)))
    assert len(p.two_theta) == 2001 and np.all(p.intensity == 1000)
    assert "2 repeat scans" in p.meta["warning_repeats"]


def test_scans_of_adjoining_ranges_are_joined(tmp_path):
    p = _xrdml(tmp_path, _scan(np.full(1001, 100)), _scan(np.full(1001, 100), 60.02, 80.02))
    assert len(p.two_theta) == 2002 and np.all(np.diff(p.two_theta) > 0) and "warning_repeats" not in p.meta


def test_partly_overlapping_scans_are_not_interleaved(tmp_path):
    p = _xrdml(tmp_path, _scan(np.full(2001, 100)), _scan(np.full(2001, 900), 59.0, 99.0, time=9.0))
    assert np.all(np.diff(p.intensity) >= 0) and np.count_nonzero(np.diff(p.intensity)) == 1
    assert "counting time" in p.meta["warning_join"] and "59.50" in p.meta["warning_overlap"]


def test_repeats_on_different_grids_are_refused(tmp_path):
    with pytest.raises(LoadError, match="cover the same angles"):
        _xrdml(tmp_path, _scan(np.full(2001, 100)), _scan(np.full(1001, 900)))


def test_the_attenuator_is_applied_to_counts_but_not_to_intensities(tmp_path):
    f = np.ones(2001)
    f[1000:1010] = 188
    att = f"<beamAttenuationFactors>{' '.join(f'{v:.0f}' for v in f)}</beamAttenuationFactors>"
    raw = np.where(f > 1, 10, 1880)
    p = _xrdml(tmp_path, _scan(raw, extra=att))
    assert np.all(p.intensity == 1880) and "attenuator" in p.meta["note_attenuator"]
    p = _xrdml(tmp_path, _scan(np.full(2001, 1880), extra=att, tag="intensities"))
    assert np.all(p.intensity == 1880) and "note_attenuator" not in p.meta


def test_intended_k_alpha_1_does_not_mean_monochromatic(tmp_path):
    """PANalytical writes intended="K-Alpha 1" on ordinary Ni-filtered doublet scans, so it says nothing of the optics."""
    assert _xrdml(tmp_path, _scan(np.full(2001, 100))).wavelength["ratio"] == 0.5


# ------------------------------------------------------------------ calibration and provenance
def test_the_calibration_curve_is_fitted_to_the_peaks_it_says_it_used(profile, monkeypatch):
    """The last round of outlier rejection used to leave the curve fitted with the peak it had just rejected."""
    import volva.instrument as inst
    t, y, _ = synth.pattern(synth.LAB6(), None, 0, seed=101, tt=np.arange(10, 125, 0.02))
    real, rng, seen = inst.fit_all, np.random.default_rng(1), 0
    for _ in range(40):
        def spoiled(*a, **k):
            fits = real(*a, **k)
            ok = [f for f in fits if f.accepted]
            for f in rng.choice(ok, 4, replace=False):
                f.fwhm *= 1 + rng.uniform(0.02, 0.6)
            return fits
        monkeypatch.setattr(inst, "fit_all", spoiled)
        prof = calibrate_from_standard(Pattern(t, y, path="lab6.xy"), C.WAVELENGTHS["Cu Ka"])[0]
        if prof.f_model != "caglioti":
            continue
        q = [p for p in prof.peaks if p["used"]]
        seen += len(q) < len(prof.peaks)
        T = np.tan(np.radians([p["two_theta"] / 2 for p in q]))
        c = np.linalg.lstsq(np.column_stack([T**2, T, np.ones_like(T)]), np.array([p["fwhm"] for p in q])**2,
                            rcond=None)[0]
        assert np.allclose(c, [prof.FU, prof.FV, prof.FW], rtol=1e-6, atol=1e-9)
    assert seen > 10


def test_provenance_records_the_model_in_use(profile):
    ip = provenance(run_analysis(sample(30, seed=3), profile, AnalysisSettings(mc_samples=200)))["instrument_profile"]
    assert ip["profile_model"] == "total" and ip["eta_coef"] == profile.eta_coef
    assert (ip["FU"], ip["FV"], ip["FW"]) == (profile.FU, profile.FV, profile.FW) and "U" not in ip


# ------------------------------------------------------------------ command line
@pytest.fixture()
def cli(tmp_path):
    env = dict(os.environ, PYTHONIOENCODING="utf-8", PYTHONPATH=str(ROOT), MPLBACKEND="Agg")

    def run(*a):
        q = subprocess.run([sys.executable, "-m", "volva", *a], cwd=tmp_path, env=env, capture_output=True, timeout=300)
        return q.returncode, (q.stdout + q.stderr).decode("utf-8", "replace")
    return run


def _write(path, pat):
    path.parent.mkdir(exist_ok=True)
    np.savetxt(path, np.column_stack([pat.two_theta, pat.intensity]), fmt="%.4f")


def test_a_batch_keeps_every_samples_results(tmp_path, cli, profile):
    profile.save(str(tmp_path / "prof.json"))
    _write(tmp_path / "A" / "s.xy", sample(20, seed=3))
    _write(tmp_path / "B" / "s.xy", sample(60, seed=4))
    _write(tmp_path / "B" / "s.dat", sample(60, seed=5))
    rc, out = cli("analyse", "A/s.xy", "B/s.xy", "B/s.dat", "A/s.xy", "--profile", "prof.json", "--no-figures", "-o", "o")
    assert rc == 0, out
    got = sorted(p.name for p in (tmp_path / "o").glob("*_report.txt"))
    assert got == ["A_s_report.txt", "B_s_dat_report.txt", "B_s_xy_report.txt"]


def test_one_bad_file_does_not_stop_the_batch(tmp_path, cli, profile):
    profile.save(str(tmp_path / "prof.json"))
    _write(tmp_path / "d" / "a_short.xy", sample(30, seed=3, tt=np.arange(10, 40, 0.02)))
    _write(tmp_path / "d" / "b_full.xy", sample(30, seed=3))
    rc, out = cli("analyse", "d/a_short.xy", "d/b_full.xy", "--profile", "prof.json", "--no-figures", "-o", "o",
                  "--tt-min", "50")
    assert rc == 1 and "Traceback" not in out and "a_short.xy" in out and "2θ limits" in out
    assert (tmp_path / "o" / "b_full_report.txt").exists()


@pytest.mark.parametrize("args, say", [
    (("calibrate", "nope.xy"), "File not found"),
    (("calibrate", "s.xy", "--wavelength", "From file"), "records no wavelength"),
    (("analyse", "s.xy", "--wavelength", "Custom"), "--ka1"),
    (("analyse", "s.xy", "--profile", "nope.json"), "nope.json")])
def test_wrong_input_gets_a_message_not_a_traceback(tmp_path, cli, args, say):
    _write(tmp_path / "s.xy", sample(30, seed=3))
    rc, out = cli(*args)
    assert rc == 2 and "Traceback" not in out and say in out, out
    assert not list(tmp_path.glob("*_profile.json"))


# ------------------------------------------------------------------ from the independent check of the first version
def test_an_aborted_repeat_is_left_out_and_said_to_be(tmp_path):
    full, part = _scan(np.full(2001, 100)), _scan(np.full(1001, 300), 20, 40)
    for scans, n in (((full, part), 100), ((part, full), 100), ((full, full, part), 200)):
        p = _xrdml(tmp_path, *scans)
        assert len(p.two_theta) == 2001 and np.all(p.intensity == n)
        assert "1 scan left out (20.00–40.00°)" in p.meta["warning_left_out"]
        assert "warning_join" not in p.meta


@pytest.mark.parametrize("second", [_scan(np.full(2000, 300), 20, 59.98), _scan(np.full(2001, 300), 20.006, 60.006)],
                         ids=["one point short", "shifted 0.3 step"])
def test_a_repeat_that_nearly_matches_is_not_spliced(tmp_path, second):
    p = _xrdml(tmp_path, _scan(np.full(2001, 100)), second)
    assert len(np.unique(p.intensity)) == 1 and "left out" in p.meta["warning_left_out"]


def test_an_unknown_counting_time_is_not_passed_over(tmp_path):
    p = _xrdml(tmp_path, _scan(np.full(2001, 100), time=0), _scan(np.full(1001, 900), 60.02, 80.02, time=9))
    assert "not recorded" in p.meta["warning_join"]


def test_an_empty_scan_or_attenuator_block_does_no_harm(tmp_path):
    p = _xrdml(tmp_path, _scan([]), _scan(np.full(2001, 100), extra="<beamAttenuationFactors> </beamAttenuationFactors>"))
    assert len(p.two_theta) == 2001 and np.all(p.intensity == 100)


def test_a_damaged_file_does_not_stop_the_batch(tmp_path, cli, profile):
    profile.save(str(tmp_path / "prof.json"))
    (tmp_path / "a_bad.xrdml").write_text(
        "<x><scan><dataPoints>" + _scan(np.full(50, 100)).split("<dataPoints>")[1].replace("100 ", "100x ", 1) + "</x>")
    (tmp_path / "a_nan.xy").write_text("\n".join(f"{20 + i / 50:.2f} nan" for i in range(100)))
    _write(tmp_path / "good.xy", sample(30, seed=3))
    rc, out = cli("analyse", "a_bad.xrdml", "a_nan.xy", "good.xy", "--profile", "prof.json", "--no-figures", "-o", "o")
    assert rc == 1 and "Traceback" not in out and (tmp_path / "o" / "good_report.txt").exists(), out


@pytest.mark.parametrize("text", ["[1]", "null", "{}"])
def test_json_that_is_not_a_profile_is_refused(tmp_path, cli, text):
    (tmp_path / "p.json").write_text(text)
    _write(tmp_path / "s.xy", sample(30, seed=3))
    rc, out = cli("analyse", "s.xy", "--profile", "p.json")
    assert rc == 2 and "Traceback" not in out and "not a Völva instrument profile" in out


def test_every_output_says_the_family_fit_is_not_to_be_quoted(faulted, profile, tmp_path):
    from volva.report import session_dict, write_families_csv
    r = _stack(faulted, profile, doublet=False)
    assert "FOR DIAGNOSIS ONLY" in text_report(r) and session_dict(r)["verdict_level"] == "critical"
    assert not any("the verdict is the six methods'" in f.text for f in r.interpretation.findings)
    assert ("cross-strain term" in methods_text(r)) == bool(r.stacking.cross_in_fit)
    write_families_csv(r, str(tmp_path / "f.csv"))
    assert "# Verdict: Not reported" in (tmp_path / "f.csv").read_text(encoding="utf-8")
    assert "FOR DIAGNOSIS ONLY" not in text_report(_stack(faulted, profile))
