#!/usr/bin/env python3
"""Generates docs/oracle-drain.md from results/oracle/*.jsonl and results/subgrid/les.jsonl."""
import json, os
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CASES = ['iso-1', 'iso-2', 'iso-3', 'thin-4', 'thin-5', 'tgv']
LEAD = {'iso-1': 2, 'iso-2': 2, 'iso-3': 2, 'thin-4': 2, 'thin-5': 2, 'tgv': 6}
base = {}
for line in open(f'{REPO}/results/subgrid/les.jsonl'):
    r = json.loads(line)
    base[(r['case'], r['n'], r['closure'])] = r

def at(r, t, key):
    row = [x for x in r['rows'] if abs(x['time'] - t) < 1e-6]
    return row[0][key] if row else float('nan')

data = {}
for n in (32, 64):
    for c in CASES:
        rows = [json.loads(l) for l in open(f'{REPO}/results/oracle/or-{c}-{n}.jsonl') if l.startswith('{')]
        assert len(rows) == 2 and all(r['finite'] for r in rows)
        t = LEAD[c]
        data[(c, n)] = {
            'oracle': at(rows[0], t, 'error'), 'oracleBS': at(rows[1], t, 'error'),
            'oracleSpec': at(rows[0], t, 'spectrumError'),
            'nrc': at(base[(c, n, 'nrc')], t, 'error'), 'nrcSpec': at(base[(c, n, 'nrc')], t, 'spectrumError'),
            'none': at(base[(c, n, 'none')], t, 'error'),
            'tail': at(rows[0], t, 'tail'),
        }
worse = sum(1 for v in data.values() if v['oracle'] > v['nrc'])
assert worse == 12, worse
# backscatter makes no material difference
assert all(abs(v['oracleBS'] - v['oracle']) < 0.01 for v in data.values())
# at 64^3 TGV the oracle spectrum is better although the field is worse
t64 = data[('tgv', 64)]
assert t64['oracleSpec'] < t64['nrcSpec'] and t64['oracle'] > t64['nrc']

def table(n):
    lines = [f'| 算例（{n}³） | oracle 误差 | oracle 谱误差 | 默认 NRC 误差 | NRC 谱误差 | 不加闭合 |',
             '|---|---:|---:|---:|---:|---:|']
    for c in CASES:
        v = data[(c, n)]
        lines.append(f"| {c} | {100 * v['oracle']:.1f}% | {v['oracleSpec']:.2f} | {100 * v['nrc']:.1f}% | "
                     f"{v['nrcSpec']:.2f} | {100 * v['none']:.1f}% |")
    return '\n'.join(lines)

doc = f'''# 判决性实验：精确匹配真实次网格抽取，预报反而更差

> **已复核两次，结论需要拆分。** 本文的 `OracleDrain3` 用 `r = L/(2E_model)` 并把速率截到 200，几乎每步触限，所以施加的并不是真实抽取。
>
> - [精确施加抽取](oracle-exact.md)：不用速率、直接扣除 `L·dt`。tgv 上的巨大差距**确实是上限伪影**（0.496 → 0.259，略优于 NRC 的 0.267）；但多数算例仍更差。更根本的原因是**真值抽取只有部分可施加**（32³ 为 64%–94%，64³ 为 85%–87%），其余壳层没有那么多能量可扣。
> - [改用真值阻尼率](oracle-recheck.md)：施加 `r_truth = L/(2E_truth)`（不含 `1/E_model`、不配总量），速率有界 ≤ 9.2，在 **12/12** 个算例上优于默认 NRC；本文放置为 0/12，精确抽取版也是 0/12。
>
> **正确的表述**：匹配"抽取量"在粗网格上部分不可达、强行实现有害；匹配"阻尼率"有效。因此本文"匹配能量收支不足以改善预报"的判定只对**抽取量**成立，不能推广到能量收支匹配这一整类目标。原文与原始数据按原样保留。

[抽取过多与能量堆积](radial-mismatch.md) 与 [三旋钮扫描](layer-scan.md) 都指向同一个方向：让闭合的阻尼在**径向分布**和**总量**上都对上真实的次网格损失。本文直接检验这个目标本身是否成立。

## 构造

`OracleDrain3`（`src/lib/turbulence/oracle.ts`）在每个壳层、每个时刻抽取**恰好等于 DNS 实测的次网格损失**：

```text
2 r(k) · E_model(k) = L_truth(k, t)   ⇒   r(k) = L_truth(k, t) / (2 E_model(k))
```

真值 `L_truth` 取自 128³ DNS 的精确逐壳层次网格损失（`results/subgrid/<case>.json`），按时间线性插值；`E_model` 是粗网格自身的能量。因此分布与总量都对上了，这是任何可部署闭合都做不到的上限情形。负值（反向散射）默认截为零；另跑一个允许负值的变体。

它**不是**可用闭合（需要真值），只用来判定"匹配能量收支"这个目标值不值得追。

## 结果

评分时刻与 [三维次网格传输](subgrid-3d.md) 一致（`tgv` 取 t = 6，其余 t = 2）。

{table(32)}

{table(64)}

**oracle 在全部 12 个（6 算例 × 2 分辨率）上都比默认 NRC 差**，误差高出 {100 * min(v['oracle'] / v['nrc'] - 1 for v in data.values()):.0f}%–{100 * max(v['oracle'] / v['nrc'] - 1 for v in data.values()):.0f}%；在多数算例上甚至不如不加闭合。允许反向散射的变体与截零版差别小于 1 个百分点，说明差别不来自反向散射。

## 判定

**匹配真实的次网格能量收支，不足以改善预报。** 这不是调参问题：oracle 已经在能量收支上做到精确。

一个直接的旁证：64³ 的 `tgv` 上 oracle 的**能谱**误差反而更小（{t64['oracleSpec']:.2f} 对 {t64['nrcSpec']:.2f}），但**流场**误差更大（{100 * t64['oracle']:.1f}% 对 {100 * t64['nrc']:.1f}%）。能谱对上了，相位/结构没有对上。

原因（解释，非本文证明）：次网格项对可分辨场的作用不只是抽走能量，它还改变动量与相位；一个在 Fourier 空间对角的阻尼率无法复现这部分作用。加上湍流的混沌放大，任何这样的偏差都会增长。

因此前两份文档提出的"把阻尼放对位置、把总量对上"是**必要而远不充分**的方向；把它们当作优化目标会继续失败。这也解释了 [三旋钮扫描](layer-scan.md) 里候选层在独立算例上全面变差。

## 限制

- oracle 用模型自身能量把损失换算成阻尼率，因此当模型谱偏离真值时，实际施加的**率**会偏离；它匹配的是"抽取量"，不是"阻尼率"。
- 真值剖面按 0.5 个时间单位线性插值，步内变化未解析。
- 每算例一次实现；`tgv` 的评分时刻与其余不同。
- 这只否定"能量收支匹配"这一目标，不否定所有次网格模型；能复现动量/相位作用的模型（例如带随机相位或张量结构的）没有被本文检验。

## 复现

```sh
npm run subgrid-3d -- les iso-1 32 oracle oracle-backscatter nrc
python3 scripts/doc-oracle.py
```

数据：`results/oracle/or-<case>-<n>.jsonl`；代码：[oracle 闭合](../src/lib/turbulence/oracle.ts)。
'''
open(f'{REPO}/docs/oracle-drain.md', 'w').write(doc)
print('ok', len(doc), 'worse', worse)
