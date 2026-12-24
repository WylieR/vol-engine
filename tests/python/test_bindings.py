import math
import pytest
import vol_engine


def test_cpp_core_bindings():
    res = vol_engine.compute_summary([2.0, 4.0, 4.0, 4.0, 5.0, 5.0, 7.0, 9.0])
    assert res.mean == pytest.approx(5.0, rel=1e-12)
    assert res.variance == pytest.approx(32.0 / 7.0, rel=1e-12)


def test_python_analysis_helper():
    returns = [0.01, -0.01, 0.02, -0.02]
    vol = vol_engine.annualized_volatility(returns, periods_per_year=252)
    expected_var = (0.01**2 + 0.01**2 + 0.02**2 + 0.02**2) / 3.0
    assert vol == pytest.approx(math.sqrt(expected_var * 252), rel=1e-12)


def test_cpp_exception_maps_to_value_error():
    with pytest.raises(ValueError):
        vol_engine.compute_summary([42.0])
