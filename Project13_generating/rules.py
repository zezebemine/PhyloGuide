"""The labelling rule written into rules.json.

It lives on the generation side because `generate` writes `rules.json`; the
reference scan (`Project13_generating.refscan.label`) imports the same dict, so there is one source.

中文说明：写进 rules.json 的判定规则。
它放在生成侧，因为 `generate` 要写 rules.json；`Project13_generating.refscan.label` 引用同一份，
保证"生成的数据说明"和"标注代码"用的是同一条规则。
"""

from __future__ import annotations


DEFAULT_RULE = {
    "rule": "mismatch",                      # 判定口径：按错配数
    "proximal_prefix": 12,                   # 近端必须完全相同的长度（与 Project13_generating.refscan.scan 的 PAM_PROXIMAL 一致）
    "d_levels": [0, 1, 2],                   # 分别输出 d=0/1/2 三档标签
    "coverage": "all_scope_exact",           # 覆盖度要求：scope 内每个物种都精确命中
}
