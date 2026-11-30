import numpy as np
import pytest

from closedloop import fit_leak_rate


def test_recovers_known_rate_exactly():
    t = np.linspace(0, 48, 25)
    c = 420.0 + 1500.0 * np.exp(-0.03 * t)
    fit = fit_leak_rate(t, c, ambient=420.0)
    assert fit.rate == pytest.approx(0.03, rel=1e-10)
    assert fit.half_life == pytest.approx(np.log(2) / 0.03, rel=1e-10)
    assert fit.r_squared == pytest.approx(1.0)


def test_recovers_rate_with_noise():
    rng = np.random.default_rng(0)
    t = np.linspace(0, 48, 200)
    c = 420.0 + 1500.0 * np.exp(-0.03 * t) * np.exp(rng.normal(0, 0.01, t.size))
    fit = fit_leak_rate(t, c, ambient=420.0)
    assert abs(fit.rate - 0.03) < 4 * fit.rate_stderr
    assert fit.rate == pytest.approx(0.03, rel=0.02)


def test_requires_points_above_ambient():
    with pytest.raises(ValueError):
        fit_leak_rate([0, 1, 2], [400, 400, 400], ambient=420.0)
