
from __future__ import annotations

import math

# 95% one-sided bar: below this the self check only prints "skiptest" instead of asserting
Z_BAR = 1.645


def two_proportion_z(successes_a: int, n_a: int, successes_b: int, n_b: int) -> float:
    if n_a <= 0 or n_b <= 0:
        return 0.0
    p_a = successes_a / n_a
    p_b = successes_b / n_b
    if p_a == p_b:
        return 0.0
    pooled = (successes_a + successes_b) / (n_a + n_b)
    variance = pooled * (1.0 - pooled) * (1.0 / n_a + 1.0 / n_b)
    if variance <= 0.0:
        return math.inf if p_a > p_b else -math.inf
    return (p_a - p_b) / math.sqrt(variance)
