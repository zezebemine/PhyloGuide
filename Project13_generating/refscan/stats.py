"""Tiny statistical helper used by the generator's self checks (stdlib only).

One function only: the self check needs to decide whether a block class really
moves the labels compared with neutral sequence, and "the rate is bigger" is not
good enough evidence on small samples.

中文说明：
自检用的小统计工具（只用标准库）。

只有一个函数：判断"某个区块类别的比例比中性区更高"这件事，究竟是真差别还是抽样噪声。
"比例更大"本身不构成证据——样本少时，0.08 与 0.04 的差别很可能只是运气。
"""

from __future__ import annotations

import math

# 95% 单侧显著性门槛：z 达不到这个值，自检就不下结论，只打印 skiptest
# 95% one-sided bar: below this the self check only prints "skiptest" instead of asserting
Z_BAR = 1.645


def two_proportion_z(successes_a: int, n_a: int, successes_b: int, n_b: int) -> float:
    """One-sided z for "rate a > rate b" using the pooled proportion.

    z is "gap / noise": the size of the difference between the two rates divided
    by how much the rates would wobble from sampling alone.  Returns 0.0 when the
    rates are equal or a group is empty, and +-inf in the degenerate cases where
    the pooled variance vanishes.  Clear `Z_BAR` and the direction is real.

    中文说明：
    两组比例的"单侧 z 值"：把差距除以噪声。标准误按合并比例计算。

    返回：z 为正表示 a 组比例更高；两组完全相等返回 0；某一组没有观测值时返回 0
    （没有证据，不说结论）。z 超过 Z_BAR 才算"方向可信"。
    """
    if n_a <= 0 or n_b <= 0:
        return 0.0
    p_a = successes_a / n_a
    p_b = successes_b / n_b
    if p_a == p_b:
        return 0.0
    pooled = (successes_a + successes_b) / (n_a + n_b)
    variance = pooled * (1.0 - pooled) * (1.0 / n_a + 1.0 / n_b)
    if variance <= 0.0:
        # 方差为 0：两组都全是成功或全是失败，方向已经"确定"，用正负无穷表示
        return math.inf if p_a > p_b else -math.inf
    return (p_a - p_b) / math.sqrt(variance)
