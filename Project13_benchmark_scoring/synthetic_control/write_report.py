"""Write the current twelve-level results directly from the saved result tables."""
from common import HERE, read_json, read_tsv

LABELS = {
    'target_precision':'目标匹配精确度', 'target_supplement':'额外目标匹配',
    'wanted_coverage':'目标物种覆盖', 'S_count':'跨物种风险数量',
    'I_count':'其他基因风险数量', 'S_similarity':'跨物种风险相似度',
    'I_similarity':'其他基因风险相似度', 'joint_dominance':'覆盖减少且风险增加',
}


def main():
    out = HERE/'results'
    baseline = {r['guide_id']:r for r in read_tsv(out/'baseline.tsv')}
    candidates = read_tsv(HERE/'data/candidates.tsv')
    audit = read_json(out/'audit.json')
    metrics = read_tsv(out/'order_metrics.tsv')
    default = next(r for r in metrics if r['parameter']=='default' and r['family']=='all')
    scans = read_tsv(out/'global_summary.tsv')
    movements = read_tsv(out/'rank_change_summary.tsv')
    cases = read_tsv(out/'rank_change_cases.tsv')
    lines = [
        '# 实验三结果：十二级预期顺序与 F 是否一致', '',
        '更新日期：2026-12-04。当前版本使用12个wanted和4个unwanted物种，八类情境各有12个不同等级、每级一条guide，共96条。旧的“四级×三个背景”面板已备份到提交目录之外。', '',
        '## 1. 搜索和默认排序结果', '',
        f"真实搜索与独立双链NGG枚举逐位点一致：{audit['search_check']['search_sites']:,}个位点，没有多报或漏报。使用生产评分模块，默认s0=i0=1。", '',
        '| 指标 | 当前结果 |', '|---|---:|',
        f"| 预先声明的组内优劣关系 | {default['total_pairs']}对 |",
        f"| 严格符合 | {default['correct']}/{default['total_pairs']} |",
        f"| 并列、未区分 | {default['tie']} |",
        f"| 反向 | {default['reversed']} |",
        f"| 十二候选完整比较链符合 | {default['exact_chains']}/{default['chains']} |",
        f"| 平均组内 Kendall tau-b | {float(default['mean_chain_kendall_tau_b']):.1f} |", '',
        '**这是受控方向一致性，不是实际编辑准确率。** 每类12个条件各不相同，已不再用相同条件的三套背景重复计数。每条链仍共享设计条件，528对关系相互依赖，不是528次独立实验。', '',
        '## 2. 十二个等级如何定义', '',
        '等级1最理想，等级12最不理想。答案由覆盖数量、位点数量和嵌套错配的条件变化预先规定，不读取CFD系数或F，不计算另一套参考总分。不同情境之间不规定生物学标准总排名。', '',
        '![八类十二级条件](figures/01_expected_order_design.png)', '',
        '图1逐项列出96条guide的条件。风险相似度中的 `nxkmm` 表示n个物种的风险位点各有k个错配，`0mm`为完美匹配。额外目标场景保留每个wanted物种的一个精确主目标，再逐步让更多额外目标出现一个固定错配，因此C一直为1。', '',
        'S/I相似度并非让单个位点产生12种错配数。位点仍只有0、1、2、3错配；通过逐个物种改变这些状态形成12种不同的整体条件。最后一个等级去掉余下的错配，等级间不表示等距的生物学差异。', '',
        '## 3. 八类 F 结果', '',
        '| 情境 | guide范围 | 第1级 F | 第12级 F | 不同F数量 | 严格关系符合 |', '|---|---|---:|---:|---:|---:|',
    ]
    for family, label in LABELS.items():
        members = sorted((r for r in candidates if r['family']==family), key=lambda r:int(r['level']))
        first,last = baseline[members[0]['guide_id']],baseline[members[-1]['guide_id']]
        row = next(r for r in metrics if r['parameter']=='default' and r['family']==family)
        distinct = len({baseline[r['guide_id']]['F_exact'] for r in members})
        lines.append(f"| {label} | {first['guide_id']}–{last['guide_id']} | {float(first['F']):.6g} | {float(last['F']):.6g} | {distinct} | {row['correct']}/{row['total_pairs']} |")
    lines += [
        '', '![十二级F结果](figures/02_expected_order_results.png)', '',
        '图2每个面板包含12根柱，分别对应12个预期等级。横轴同时给出等级与guide编号；全部面板均从左到右严格下降。H面板使用对数纵轴，以展示最低分附近的差异，其余面板使用线性纵轴。', '',
        '完整CTSI/F及全列表名次见[baseline.tsv](results/baseline.tsv)，组内预期与实际名次见[within_group_ranks.tsv](results/within_group_ranks.tsv)。', '',
        'S_similarity最后一级使4个unwanted物种都有精确目标，C=0，因此F=0。I_similarity中的OTHER精确匹配只增加I，不改变C，因此其末级F=0.5。', '',
        '## 4. 全列表参数变化', '',
        '每次给全部96条guide统一设置s0或i0，另一参数固定为1。七个取值为0.1、0.2、0.5、1、2、5、10，共14次单参数扫描，包含两次默认参数设置。所有设置均保留528/528对严格关系以及8/8条完整链。', '',
        '| 参数值 | s0扫描平均绝对名次变化 | i0扫描平均绝对名次变化 |', '|---:|---:|---:|',
    ]
    for value in ('0.1','0.2','0.5','1','2','5','10'):
        s = next(r for r in scans if r['parameter']=='s0' and r['value']==value)
        i = next(r for r in scans if r['parameter']=='i0' and r['value']==value)
        lines.append(f"| {value} | {float(s['mean_abs_rank_change']):.3f} | {float(i['mean_abs_rank_change']):.3f} |")
    lines += [
        '', '![参数敏感性](figures/03_parameter_sensitivity.png)', '',
        '图3上排回答组内明确关系是否保留，下排回答全列表相对默认排名移动多大。跨情境没有预设标准总排名，所以后者只作敏感性分析。所有设置都通过方向检验，不能据此挑出湿实验最优s0/i0。', '',
        '### 4.1 大幅变化的全部候选', '',
        '以绝对名次变化≥10作为展示阈值，没有统计显著性的含义。每个等级现在只有一条guide，因此候选数也就是不同设计条件的数量。', '',
        '| 全局设置 | 变化≥10名 | 自身F改变 | 自身F不变、仅竞争变化 |', '|---|---:|---:|---:|',
    ]
    for row in movements:
        if float(row['value']) in (.1,10):
            lines.append(f"| {row['parameter']}={row['value']} | {row['large_guides']} | {row['direct_large']} | {row['competition_only_large']} |")
    lines += ['', '![全部大幅变化](figures/05_large_rank_changes.png)', '',
              '绿色表示自身F变化，棕色表示自身F不变、竞争者移动导致的名次变化。图中保留全部达到阈值的候选，没有再按三个相同背景挑代表。', '',
              '### 4.2 代表候选：方向与幅度', '',
              '| 全局设置 | guide | 基线S / I | F变化 | 名次变化 |', '|---|---|---|---|---|']
    selections = [('s0','10','g048'),('s0','0.1','g040'),('i0','10','g060'),
                  ('i0','0.1','g052'),('s0','10','g073'),('s0','0.1','g030')]
    for parameter,value,guide in selections:
        row = next(r for r in cases if (r['parameter'],r['value'],r['guide_id'])==(parameter,value,guide))
        lines.append(f"| {parameter}={value} | {guide} | {float(row['S']):.6g} / {float(row['I']):.6g} | {float(row['baseline_F']):.6g} → {float(row['new_F']):.6g} | {row['baseline_rank']} → {row['new_rank']} |")
    lines += [
        '', '**跨物种风险：** g048在每个unwanted物种有11个一错配TARGET位点，共44个；单点CFD=0.5，所以S=5.5。g040每个unwanted物种有3个位点，共12个，S=1.5。放松s0时，这些候选因跨物种惩罚减弱而获益；提高排名表示模型更容忍这种风险，不表示序列变得更安全。', '',
        '**其他基因风险：** g060在16个物种中各有11个OTHER一错配位点，共176个，I=5.5。它与g048的默认F相同，但风险角色不同；调大i0主要放松前者，调大s0主要放松后者。', '',
        '**幅度：** g048的S比g040大，分数对s0的相对反应更强。但名次还取决于附近竞争者和原有排名，不能把移动名数直接解释为生物学风险大小。逐对竞争者清单和移除/新增排在前方的候选数见[rank_change_crossings.tsv](results/rank_change_crossings.tsv)。', '',
        '**纯竞争变化：** g073的S=0，调整s0后其F不变，却会被S惩罚放松后获益的候选超过。g030覆盖7/12个wanted物种且S=I=0，收紧风险惩罚时自身分数不变，也可能因竞争者下降而提前。', '',
        '![代表候选完整参数轨迹](figures/06_rank_change_mechanisms.png)', '',
        '## 5. 独立保留的 limitation', '',
        '原截图例子仍用其冻结的4 wanted、4 unwanted输入，与新的16物种主面板分开计算。g01每个目标物种一个精确目标、无风险，F=1；g44每个目标物种三个精确目标，并带S风险，F≈2.171866。两者收益和风险同时增加，未给它们编造标准优劣，不进入528对关系。', '',
        '![收益风险补偿](figures/04_limitation_tradeoff.png)', '',
        '它说明多个目标位点的线性累加可以补偿风险。若任务硬性要求完全避免某类风险，F排序不能替代该约束；多个目标位点也不等于真实敲除收益按同样倍数增长。', '',
        '## 6. 证据范围', '',
        '本次增加的是不同受控条件的数量，不是独立生物学重复。固定嵌套错配和单方向数量变化本身具有单调性，通过检验主要支持搜索交接、角色汇总、归一化和F计算符合设计；不能验证任意序列的真实切割强弱、收益风险权重或安全性。外部实验一、二保持原数据与结果。', '',
        '数据、生产源码及版本哈希见[audit.json](results/audit.json)；预期答案哈希见[order_audit.json](results/order_audit.json)。', '',
    ]
    (HERE/'RESULTS.md').write_text('\n'.join(lines),encoding='utf-8')
    print('Updated synthetic_control/RESULTS.md from current result tables.')


if __name__=='__main__':
    main()
