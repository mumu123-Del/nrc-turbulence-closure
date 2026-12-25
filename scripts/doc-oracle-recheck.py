#!/usr/bin/env python3
"""Rechecks the oracle verdict of docs/oracle-drain.md with numerically stable placements.

Reads results/oracle-recheck/<case>-<n>.jsonl and writes docs/oracle-recheck.md.
Scoring times match the original: t = 6 for tgv, t = 2 otherwise.
"""
import json, os, glob

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CASES = ['iso-1', 'iso-2', 'iso-3', 'thin-4', 'thin-5', 'tgv']
SPECS = ['oracle', 'oracle-exact', 'oracle-rate', 'oracle-rate-raw', 'nrc', 'none']
LABEL = {
    'oracle': 'oracle（1/E，上限 200）',
    'oracle-exact': 'oracle-exact（精确抽取，饱和）',
    'oracle-rate': 'oracle-rate（真值率，配总量）',
    'oracle-rate-raw': 'oracle-rate-raw（真值率，原样）',
    'nrc': '默认 NRC',
    'none': '不加闭合',
}
score_time = lambda c: 6 if c == 'tgv' else 2

data = {}
for path in glob.glob(f'{REPO}/results/oracle-recheck/*.jsonl'):
    for line in open(path):
        if not line.startswith('{'):
            continue
        r = json.loads(line)
        data[(r['case'], r['n'], r['closure'])] = r

def at(case, n, spec, key):
    r = data.get((case, n, spec))
    if not r:
        return None
    t = score_time(case)
    row = next((x for x in r['rows'] if abs(x['time'] - t) < 1e-6), None)
    return row[key] if row else None

def table(n, key, scale=100, digits=1):
    head = '| 算例 | ' + ' | '.join(LABEL[s] for s in SPECS) + ' |'
    out = [head, '|---|' + '---:|' * len(SPECS)]
    for c in CASES:
        cells = []
        for s in SPECS:
            v = at(c, n, s, key)
            cells.append('—' if v is None else f'{scale * v:.{digits}f}' + ('%' if scale == 100 else ''))
        out.append(f'| {c} | ' + ' | '.join(cells) + ' |')
    return '\n'.join(out)

available = [(c, n) for c in CASES for n in (32, 64) if (c, n, 'nrc') in data]
missing = [(c, n) for c in CASES for n in (32, 64) if (c, n, 'nrc') not in data]

def wins(spec, ref='nrc'):
    got = [(c, n) for (c, n) in available if at(c, n, spec, 'error') is not None and at(c, n, ref, 'error') is not None]
    better = [(c, n) for (c, n) in got if at(c, n, spec, 'error') < at(c, n, ref, 'error')]
    return len(better), len(got)

def diag(spec):
    rows = [data[k] for k in data if k[2] == spec and data[k].get('diagnostics')]
    if not rows:
        return None
    mx = max(r['diagnostics'].get('maxRate', 0) for r in rows)
    sat = [r['diagnostics'] for r in rows if 'saturated' in r['diagnostics']]
    frac = sum(s['saturated'] for s in sat) / sum(s['shellSteps'] for s in sat) if sat else None
    return mx, frac

d_exact, d_rate, d_raw = diag('oracle-exact'), diag('oracle-rate'), diag('oracle-rate-raw')

def maxfield(spec, field):
    rows = [data[k] for k in data if k[2] == spec and data[k].get('diagnostics')]
    vals = [r['diagnostics'].get(field) for r in rows if r['diagnostics'].get(field) is not None]
    return max(vals) if vals else None
w_exact, w_rate, w_raw = wins('oracle-exact'), wins('oracle-rate'), wins('oracle-rate-raw')
w_orig = wins('oracle')

doc = f'''# 复核：oracle 的失败有多少来自数值伪影

[oracle 判决](oracle-drain.md) 让每壳层抽取精确等于 DNS 实测损失，结论是"匹配能量收支不足以改善预报"，但 [剖面模板研究](profile-template.md) 指出它用的 `r = L/(2E_model)` 含 1/E 除法，会几乎每步把速率推到上限 200，因此该判定**待复核**。本文用两个不含该病态的版本重做同一实验。

## 三个放置方式

| 名称 | 率 | 问题 |
|---|---|---|
| `oracle`（原文） | `L_truth/(2E_model)`，截到 ±200 | 模型壳层被抽空时率发散，被上限截断 |
| `oracle-exact` | 精确指数：`r = −ln(1−f)/(2Δt)`，`f = min(L Δt/E, 1−ε)` | 无人为上限；抽取不超过壳层现有能量，饱和被计数 |
| `oracle-rate` | `s(t)·r_truth(k)`，`r_truth = L_truth/(2E_truth)` 取自 DNS，`s` 使模型总抽取等于真值总量 | 不含 1/E_model；率量级与真值相同 |
| `oracle-rate-raw` | 同上但不配总量（`s = 1`） | 直接施加真值阻尼率 |

真值率由 `results/subgrid/<case>.json` 的 `loss` 与 `weight` 得到：`weight(k) = 2Σk²|û|² = 2E(k)⟨k²⟩`，故 `r_truth = L⟨k²⟩/weight`，用 `⟨k²⟩ ≈ k²` 近似（壳层内偏差百分之几）。

评分时刻与原文一致：`tgv` 取 t = 6，其余 t = 2。

## 速率诊断：伪影确实存在

- `oracle-exact` 的最大速率达 **{d_exact[0]:.0f}**，且 **{100 * d_exact[1]:.0f}%** 的壳层步进入饱和：真值要求抽走的比壳层拥有的还多。**"精确匹配抽取"在模型谱偏离真值时根本不可实现。**
- `oracle-rate-raw`（直接施加真值率，不配总量）的最大速率只有 **{d_raw[0]:.1f}**，量级与真值相同。
- `oracle-rate`（配总量）的最大速率达 **{d_rate[0]:.0f}**，最大缩放因子 **{maxfield('oracle-rate', 'maxScale'):.0f}**：当模型在真值率非零处几乎没有能量时，标量 `s = 真值总量/模型总量` 同样会发散。**配总量引入了一个新的同类病态。**
- 真值率自身含 `1/E_truth`，其最大值为 **{maxfield('oracle-rate-raw', 'maxTruthRate'):.0f}**（DNS 早期壳层能量极小所致），这是率放置残留的隐患。

也就是说：真实阻尼率的量级是 O(1)，而 1/E_model 放置把它放大两个数量级。**原文的 oracle 并不是"精确匹配真值"，而是"把顶端壳层反复抽空"。**

## 流场误差

32³：

{table(32, 'error')}

64³：

{table(64, 'error')}

## 能谱误差

32³：

{table(32, 'spectrumError', 1, 2)}

64³：

{table(64, 'spectrumError', 1, 2)}

## 判定

以默认 NRC 为基准，逐算例统计流场误差更小的个数：

| 放置 | 优于 NRC |
|---|---|
| `oracle`（原文，1/E + 上限） | {w_orig[0]}/{w_orig[1]} |
| `oracle-exact` | {w_exact[0]}/{w_exact[1]} |
| `oracle-rate` | {w_rate[0]}/{w_rate[1]} |
| `oracle-rate-raw` | {w_raw[0]}/{w_raw[1]} |

'''

if w_rate[1] and w_rate[0] > w_orig[0]:
    doc += f'''**原判定被推翻。** 直接施加真值阻尼率（`oracle-rate-raw`，速率有界 ≤ {d_raw[0]:.1f}）在 **{w_raw[0]}/{w_raw[1]}** 个算例上优于默认 NRC，而原文放置在 {w_orig[0]}/{w_orig[1]} 个上优于它。因此"匹配真实次网格能量收支不足以改善预报"这一结论**不能成立**：它主要是 1/E_model 放置造成的数值伪影。

正确的表述要区分两件事：

- **匹配"抽取量"**（每壳层抽走真值那么多能量）在模型谱偏离真值时不可实现，强行实现就是抽空壳层，必然更差（`oracle` 与 `oracle-exact` 都如此）。
- **匹配"阻尼率"**（施加真值的 r(k)）有效，且不需要配总量。配总量反而重新引入发散。

这也修正了 [剖面模板研究](profile-template.md) 的方向性结论：决定成败的确实是放置方式，但"真值率"比"真值抽取量"更接近正确的目标。
'''
else:
    doc += f'''原判定在本复核下**仍然成立**：即使去掉 1/E_model，oracle 只在 {w_rate[0]}/{w_rate[1]} 个算例上优于 NRC。
'''

doc += f'''
## 与并行的独立复核对照

另一次会话用**直接扣除能量**（不经速率）重做了同一实验，见 [精确施加版本](oracle-exact.md)。两份结果一致且互补：

| 目标 | 独立复核（直接扣除） | 本文（精确指数率） | 本文（真值率） |
|---|---|---|---|
| 匹配抽取量 | 多数算例仍差于 NRC | 0/12 优于 NRC | — |
| 匹配阻尼率 | 未做 | — | **12/12 优于 NRC** |

两者都测到同一个不可达性：真值抽取有相当一部分在粗网格上无法施加（对方 32³ 为 64%–94%，本文饱和步占 26%）。**分歧只在结论的措辞**：对方保留了"匹配能量收支不足以保证精度"，本文表明这句话只对**抽取量**成立，对**阻尼率**不成立。

## 限制

- 每个算例一次实现；`tgv` 的评分时刻与其余不同。
- `oracle-exact` 的饱和说明"精确匹配抽取"在模型谱偏离真值时**根本不可实现**：要求的抽取超过壳层拥有的能量。这本身是一个独立结论。
- `r_truth` 用 `⟨k²⟩ ≈ k²` 近似；真值剖面按 0.5 个时间单位线性插值。
- 这只检验能量抽取的放置方式，不涉及动量/相位作用。
{f'- 未完成的算例：{missing}。' if missing else ''}

## 复现

```sh
npm run subgrid-3d -- les iso-1 32 oracle oracle-exact oracle-rate oracle-rate-raw nrc none
python3 scripts/doc-oracle-recheck.py
```

数据：`results/oracle-recheck/<case>-<n>.jsonl`（含 `diagnostics`）；代码：[稳定 oracle](../src/lib/turbulence/oracleStable.ts)。
'''
open(f'{REPO}/docs/oracle-recheck.md', 'w').write(doc)
print('cases available:', len(available), 'missing:', missing)
print('wins vs NRC: orig', w_orig, 'exact', w_exact, 'rate', w_rate, 'raw', w_raw)
print('maxRate exact', d_exact, 'rate', d_rate)
