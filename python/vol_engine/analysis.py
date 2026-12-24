import math
from collections.abc import Sequence

from ._core import compute_summary


def annualized_volatility(returns: Sequence[float], periods_per_year: int = 252) -> float:
    """Example Python helper delegating heavy math to C++ _core."""
    stats = compute_summary(list(returns))
    return math.sqrt(stats.variance * periods_per_year)