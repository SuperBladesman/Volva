"""Forward models of stacking faults (4.2, #47)."""
import numpy as np
import pytest

from volva import forward as fw


def test_unaffected_rods_carry_nothing_between_bragg_points():
    m = fw.BuiltinRecursion()
    for kind, fault in [("ABC", "twin"), ("ABC", "inversion"), ("two-layer", "persistent"), ("two-layer", "isolated")]:
        off = m.rod(kind, fault, 0.1, 1, 1, np.array([0.21, 0.5, 0.77]))
        assert np.all(np.abs(off) < 1e-6)


@pytest.mark.parametrize("kind,fault,hkl", [("ABC", "twin", (0, 1, 5)), ("ABC", "inversion", (0, 1, 5)),
                                            ("two-layer", "persistent", (1, 0, 2)),
                                            ("two-layer", "persistent", (1, 0, 3)),
                                            ("two-layer", "isolated", (1, 0, 3))])
def test_first_order_breadth_at_small_p(kind, fault, hkl):
    """At p = 0.02 the rod breadth is Warren's coeff * p / 2 to within 3 %."""
    b, _ = fw.BuiltinRecursion().line(kind, fault, 0.02, *hkl)
    assert b == pytest.approx(fw.first_order_coeff(kind, fault, hkl[2]) * 0.02 / 2, rel=0.03)


def test_first_order_bias_grows_as_in_the_design_note():
    m = fw.BuiltinRecursion()
    r = [m.line("ABC", "twin", p, 0, 1, 5)[0] / (p / 2) for p in (0.02, 0.05, 0.10)]
    assert r[0] == pytest.approx(1.02, abs=0.01) and r[1] == pytest.approx(1.05, abs=0.015)
    assert r[2] == pytest.approx(1.11, abs=0.02)


def test_inversions_shift_the_two_l_classes_oppositely_and_twins_hardly_at_all():
    m = fw.BuiltinRecursion()
    b1, s1 = m.line("ABC", "inversion", 0.03, 1, 0, 7)       # l = 7, l mod 3 = 1
    b2, s2 = m.line("ABC", "inversion", 0.03, 0, 1, 8)       # l = 8, l mod 3 = 2
    assert s1 / b1 > 0.1 and s2 / b2 < -0.1
    bt, st = m.line("ABC", "twin", 0.03, 1, 0, 7)
    assert abs(st / bt) < 0.05


def test_calibration_inverts_to_the_input():
    lines = [((0, 1, 5), 0.6, 1.0), ((1, 0, 7), 0.72, 1.0), ((0, 1, 8), 0.77, 1.0)]
    cal = fw.calibration("ABC", "twin", lines)
    for p in (0.01, 0.05, 0.13):
        b = np.interp(p, cal.p, cal.b_L)
        assert cal.probability(b) == pytest.approx(p, rel=0.02)
    assert np.isnan(cal.probability(10.0))


def test_registry_has_the_builtin_model_and_takes_entry_points(monkeypatch):
    class EP:
        name = "mymodel"

        @staticmethod
        def load():
            class M:
                name = "my model"

                def rod(self, *a, **k):
                    return np.zeros(1)
            return M

    import importlib.metadata as md
    monkeypatch.setattr(md, "entry_points", lambda group=None: [EP()] if group == "volva.forward_models" else [])
    reg = fw.registry()
    assert isinstance(reg["builtin"], fw.BuiltinRecursion)
    assert reg["mymodel"].name == "my model"


def test_gsas2_layers_follow_the_same_fault_models():
    lay = fw.GSASIIDiffax.layers("ABC", "twin", 0.05, 2.89, 5.6)
    P = np.array([[t[0] for t in row] for row in lay["Transitions"]])
    assert P == pytest.approx(np.array([[0.95, 0.05], [0.05, 0.95]]))
    # ++ is a step of (2/3, 1/3); +- is eclipsed
    assert lay["Transitions"][0][0][1:3] == pytest.approx([2 / 3, 1 / 3])
    assert lay["Transitions"][0][1][1:3] == pytest.approx([0.0, 0.0])
    with pytest.raises(ValueError):
        fw.GSASIIDiffax.layers("two-layer", "isolated", 0.05, 2.89, 5.6)


@pytest.mark.skipif(not fw.GSASIIDiffax.available(), reason="GSAS-II with its DIFFaX binary is not installed")
def test_gsas2_pattern_has_sharp_unaffected_lines():  # pragma: no cover - runs only where GSAS-II is installed
    g = fw.GSASIIDiffax()
    tt = np.arange(14, 70, 0.01)
    y = g.powder(g.layers("ABC", "twin", 0.05, 2.89, 5.6), tt)
    assert y.max() > 0


def test_gsas2_layers_give_prismatic_interlayers():
    """Review finding: across a ++ step the top oxygen of one slab must sit over the bottom oxygen of the next."""
    lay = fw.GSASIIDiffax.layers("ABC", "twin", 0.0, 2.89, 5.6)
    up = {a[0]: (a[2], a[3], a[4]) for a in lay["Layers"][0]["Atoms"]}
    top = next(v for v in up.values() if v[2] > 0 and v[2] < 0.5)
    bottom = next(v for v in up.values() if v[2] < 0)
    dx, dy = lay["Transitions"][0][0][1:3]          # the ++ step
    nxt = ((bottom[0] + dx) % 1, (bottom[1] + dy) % 1)
    assert nxt == pytest.approx(((top[0]) % 1, (top[1]) % 1), abs=1e-9)


def test_calibration_is_not_inverted_where_it_falls():
    """#62: a curve that stops rising with p is inverted only up to where it rises."""
    import numpy as np
    from volva.forward import Calibration
    cal = Calibration(kind="ABC", fault="twin", p=np.array([0.01, 0.05, 0.10, 0.20]),
                      b_L=np.array([0.005, 0.025, 0.05, 0.04]))
    assert abs(cal.probability(0.025) - 0.05) < 1e-9
    assert np.isfinite(cal.probability(0.045))
    assert np.isnan(cal.probability(0.06))


def test_robust_sd_keeps_unbounded_draws():
    """#62: infinite draws (an unbounded size) widen the spread instead of being dropped."""
    import numpy as np
    from volva.stacking import _robust_sd
    x = np.concatenate([np.full(70, 20.0), np.full(30, np.inf)])
    assert np.isinf(_robust_sd(x))
    assert abs(_robust_sd(np.linspace(10, 30, 101)) - 6.8) < 0.3
