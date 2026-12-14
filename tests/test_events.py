import numpy as np
import pytest

from tclifeline import events, risk


def test_global_calibration():
    seeds = dict.fromkeys(range(20), 500000)
    c = events.calibrate(seeds)
    assert c == pytest.approx(8490)
    assert events.parent_rates(c, seeds, [0])[0] * 100000 == pytest.approx(84.9)
    future = dict.fromkeys(range(20), 400000)
    assert events.parent_rates(c, future, [4])[0] * 100000 == pytest.approx(106.125)
    with pytest.raises(ValueError):
        events.calibrate({0: 0})


def test_event_rates():
    """The sampled annual weights come from the production program."""
    counts = {y: 500000 + y * 10000 for y in range(20)}
    rates = events.parent_rates(8000, counts, [0, 10, 19])
    np.testing.assert_equal(risk.annual_weights(rates, [0.1, 0.01, 1]),
                            [0.008, 0.06666666666666667, 0.0005797101449275362])


def test_native_endpoints():
    result = events.track_stratum(2000, 3, np.arange(5) * 864000, [3, 3, 100, 110, 200],
                                  [0, 0, 0, 0, 0], [0, 17, 18, 65, 13])
    assert result == "WP|Q2|V3|D1"
    assert events.stratum(1, 33, 359, -2, 1, -2) == "SA|Q1|V1|D0"
    assert events.stratum(7, 50, 180, 1, 180, 1) == "EP|Q3|V2|D0"
    with pytest.raises(ValueError):
        events.track_stratum(2000, 1, [0], [0], [0], [17.9])


def test_geography():
    """The great-circle displacements come from the production program."""
    assert events.displacement(359, 0, 1, 0) == pytest.approx(222.39016047, abs=1e-8)
    assert events.displacement(91, 12, 131, 13) == pytest.approx(4339.40250725, abs=1e-8)
    assert [events.sector(x, 0) for x in (0, 30, 100, 180, 260)] == ["NA", "NI", "WP", "EP", "NA"]
    assert [events.sector(x, -1) for x in (0, 20, 100, 180, 290)] == ["SA", "SI", "AU", "SP", "SA"]


def test_allocation_and_draw():
    """Stratum sizes and sampled indices come from the production program."""
    labels = np.repeat([0, 1, 2], [5, 8, 2])
    rows, pi = events.draw(labels, 8)
    np.testing.assert_equal(events.allocation([5, 8, 2], 8), [2, 4, 2])
    np.testing.assert_equal(rows, [2, 4, 7, 9, 10, 12, 13, 14])
    np.testing.assert_equal(pi, [0.4, 0.4, 0.5, 0.5, 0.5, 0.5, 1, 1])
    assert set(events.draw(labels, 6)[0]) <= set(rows)
    np.testing.assert_equal(events.allocation([1, 4, 4], 6), [1, 3, 2])
    with pytest.raises(ValueError):
        events.draw(labels, 4)
    with pytest.raises(ValueError):
        events.draw(labels, 7.5)


def test_radius_binding():
    """Parent radii in meters come from the production program."""
    assert events.RADIUS_KM == (740.7, 881.0, 1054.4)
    radii = events.outer_radii()
    np.testing.assert_equal(radii[:6], [1000708.405, 601141.571, 847777.465,
                                       660960.756, 786728.288, 789148.545])
    assert radii.shape == (100000,)


def test_downscaling_interface(monkeypatch):
    import sys
    from types import SimpleNamespace

    calls = []
    masks = SimpleNamespace(generate_land_masks=lambda: calls.append("land"))
    compute = SimpleNamespace(compute_downscaling_inputs=lambda: calls.append("forcing"),
                              run_downscaling=calls.append)
    monkeypatch.setitem(sys.modules, "scripts", SimpleNamespace(generate_land_masks=masks))
    monkeypatch.setitem(sys.modules, "util", SimpleNamespace(compute=compute))
    events.downscale()
    assert calls == ["land", "forcing", "GL"]
