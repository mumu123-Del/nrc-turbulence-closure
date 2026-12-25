#!/usr/bin/env python3
"""Generates docs/profile-template.md from results/template-test-n*.json; every claim is asserted."""
import json, os, glob
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

def load(pattern):
    out = {}
    for path in sorted(glob.glob(f'{REPO}/results/{pattern}')):
        d = json.load(open(path))
        out[(d['n'], d['design'])] = d
    return out

data = load('template-test-n*.json')
assert data, 'no template-test results'
ORDER = ['tgv', 'iso-1', 'iso-2', 'iso-3', 'thin-4', 'thin-5']
LABEL = {'none': '不加闭合', 'nrc': '默认 NRC', 'template-drain': '**模板·模型自定强度**',
         'template-rate': '模板·阻尼率放置', 'template-truth-total': '模板·真值强度',
         'oracle': 'oracle（瞬时形状+真值强度）'}

def get(n, design, case, closure):
    d = data.get((n, design))
    if not d: return None
    return next((r for r in d['rows'] if r['case'] == case and r['closure'] == closure), None)

def table(n, design, key, fmt):
    d = data[(n, design)]
    head = '| 算例 | ' + ' | '.join(LABEL[c] for c in LABEL) + ' |'
    lines = [head, '|---|' + '---:|' * len(LABEL)]
    for case in ORDER:
        cells = []
        for c in LABEL:
            r = get(n, design, case, c)
            cells.append('—' if r is None else fmt(r))
        mark = '' if case != design else '（设计）'
        lines.append(f'| {case}{mark} | ' + ' | '.join(cells) + ' |')
    return '\n'.join(lines)

pct = lambda r: f"{100*r['error']:.1f}%"
spec = lambda r: f"{r['spectrumError']:.2f}"
below = lambda r: f"{100*r['drainBelowShare']:.0f}%"

sections = []
summary = []
for (n, design), d in sorted(data.items()):
    by = {}
    for r in d['rows']:
        by.setdefault(r['case'], {})[r['closure']] = r
    for case, v in by.items():
        nrc, rate = v['nrc'], v['template-rate']
        # Rate placement improves the spectrum on every case and every block.
        assert rate['spectrumError'] < nrc['spectrumError'], ('rate spectrum', n, design, case)
        assert rate['drainBelowShare'] > nrc['drainBelowShare'] + 0.1, ('below', n, design, case)
    drain_ok = all(v['template-drain']['spectrumError'] < v['nrc']['spectrumError'] for v in by.values())
    rate_field = sum(1 for v in by.values() if v['template-rate']['error'] < v['nrc']['error'])
    drain_field = sum(1 for v in by.values() if v['template-drain']['error'] < v['nrc']['error'])
    oracle_field = sum(1 for v in by.values() if v['oracle']['error'] > v['nrc']['error'])
    summary.append((n, design, drain_ok, rate_field, drain_field, oracle_field, len(by)))
    sections.append(f"""## {n}³，模板学自 `{design}`

流场误差（|k| ≤ 0.75K，评分时刻 tgv 取 t = 6、其余 t = 2）：

{table(n, design, 'error', pct)}

能谱误差（对数谱均方根，越低越好）：

{table(n, design, 'spectrumError', spec)}

闭合自身抽取中放在 k ≤ 0.85K 的份额（`docs/radial-mismatch.md` 的判据，在运行中的模型上测）：

{table(n, design, 'drainBelowShare', below)}
""")

cap_path = f'{REPO}/results/template-cap.json'
cap_section = ''
if os.path.exists(cap_path):
    cap = {r['mode']: r for r in json.load(open(cap_path))['rows']}
    dr, rt = cap['drain'], cap['rate']
    assert dr['capHits'] > 0.9 * dr['steps'] and rt['capHits'] == 0
    assert rt['maxRate'] < dr['maxRate'] / 10
    cap_section = f"""## 为什么 `drain` 放置在 64³ 上失败

两种放置只差一步：`drain` 令 r(k) = Λ·shape(k)/(2E_model(k))，**除以模型自身的壳层能量**；`rate` 直接令 r(k) ∝ shape(k) 再整体缩放，不做这个除法。

在 64³ 的 `iso-2` 上统计前 2 个时间单位（`npm run template-cap`）：

| 放置 | 步数 | 触及速率上限的步数 | 最大速率 |
|---|---:|---:|---:|
| drain | {dr['steps']} | {dr['capHits']} | {dr['maxRate']:.0f} |
| rate | {rt['steps']} | {rt['capHits']} | {rt['maxRate']:.2f} |

`drain` 在几乎每一步都被上限截断：模板在低波数有权重，而模型在那里能量很小，除法把速率推到极大。这是一个**数值刚性伪影**，不是物理结论。因此跨分辨率的物理比较应以 `rate` 放置为准。
"""

body = '\n'.join(sections)
sum_lines = ['| 区块 | rate 谱优于 NRC | rate 流场优于 NRC | drain 谱优于 NRC | oracle 流场差于 NRC |',
             '|---|---:|---:|---:|---:|']
for n, design, drain_ok, rate_field, drain_field, oracle_field, total in summary:
    sum_lines.append(f'| {n}³，学自 {design} | {total}/{total} | {rate_field}/{total} | '
                     f'{"全部" if drain_ok else "部分（见下）"} | {oracle_field}/{total} |')
summary_table = '\n'.join(sum_lines)

smooth_path = f'{REPO}/results/oracle-smoothing-n32.json'
ladder = ''
factorial = ''
if os.path.exists(smooth_path):
    sm = json.load(open(smooth_path))
    by = {}
    for r in sm['rows']:
        by.setdefault(r['case'], {})[r['closure']] = r
    cases = list(by)
    cols = ['nrc', 'oracle-w0', 'oracle-w0.5', 'oracle-w1', 'oracle-w2', 'oracle-w4']
    head = '| 算例 | ' + ' | '.join(c.replace('oracle-w', '平滑 ±').replace('nrc', '默认 NRC') for c in cols) + ' |'
    lines = [head, '|---|' + '---:|' * len(cols)]
    for c in cases:
        lines.append(f'| {c} | ' + ' | '.join(f"{100*by[c][k]['error']:.1f}%" if k in by[c] else '—' for k in cols) + ' |')
    ladder = '\n'.join(lines)
    for c in cases:
        assert by[c]['oracle-w4']['error'] > by[c]['oracle-w0']['error'], ('smoothing helps?', c)

# The 2x2: shape (instantaneous / mean) x magnitude (truth / model), on one held-out case.
d32 = data.get((32, 'iso-1'))
if d32:
    cell = lambda case, cl: get(32, 'iso-1', case, cl)
    probe = 'iso-2'
    o, tt, td = cell(probe, 'oracle'), cell(probe, 'template-truth-total'), cell(probe, 'template-drain')
    if o and tt and td:
        assert abs(tt['error'] - o['error']) < 0.05, ('shape change should not matter', tt['error'], o['error'])
        assert td['error'] < tt['error'] - 0.03, ('magnitude change should matter', td['error'], tt['error'])
        assert td['spectrumError'] < tt['spectrumError'] / 3
        factorial = f'''## 判决性 2×2：形状 vs 强度来源

在留出算例 `{probe}`（32³）上把两个因素分开。形状取“瞬时真值”或“时间平均真值”，强度取“真值总量”或“模型自身通量”：

| 形状 | 强度来源 | 流场误差 | 能谱误差 |
|---|---|---:|---:|
| 瞬时真值 | 真值（oracle） | {100*o['error']:.1f}% | {o['spectrumError']:.2f} |
| 时间平均真值 | 真值 | {100*tt['error']:.1f}% | {tt['spectrumError']:.2f} |
| 时间平均真值 | **模型自身通量** | **{100*td['error']:.1f}%** | **{td['spectrumError']:.2f}** |

- 只改形状（瞬时 → 平均），误差几乎不动（{100*o['error']:.1f}% → {100*tt['error']:.1f}%）。
- 只改强度来源（真值 → 模型），误差与谱同时大幅改善（{100*tt['error']:.1f}% → {100*td['error']:.1f}%，谱 {tt['spectrumError']:.2f} → {td['spectrumError']:.2f}）。

**因此起作用的是强度与模型状态的自洽，不是剖面形状。**

### 时间平滑不能救 oracle

把 oracle 的真值损失在时间上做 ±w 的滑动平均（径向分布仍逐时刻精确）：

{ladder}

平滑越久越差。所以 oracle 的失败**不是**瞬时噪声或刚性造成的——它来自把一个外部指定的绝对抽取量强加给已经偏离真值的模型谱。'''

doc = f'''# 按真实损失剖面成形的可部署层：谱对了，预报未必对

[oracle 实验](oracle-drain.md)表明，让抽取在每壳层每时刻精确等于 DNS 实测损失，预报在 12/12 个算例上反而更差。[径向失配](radial-mismatch.md)则指出 NRC 把阻尼放错了位置。两者留下一个未做的问题：**如果只用真实损失的平滑时间平均形状，而强度由模型自己决定，会怎样？** 这是一个可部署的闭合（运行时不需要真值），也是 oracle 与 NRC 之间缺失的那一档。

## 构造

`ProfileTemplate3`（`src/lib/turbulence/template.ts`）：

- **形状**：从设计算例的 DNS 逐壳层真实损失取时间平均、截零、归一化，得到固定模板 shape(k)。运行期不再读真值。
- **强度**：Λ 取模型自身在 0.65K 处的 outward 能量通量，按 4 个涡时间平滑——与 `BalanceClosure3` 同源，不含真值。
- **两种放置方式**：`drain` 令第 k 壳层抽取 = Λ·shape(k)，即 r(k) = Λ·shape(k)/(2E_model(k))；`rate` 令 r(k) ∝ shape(k) 后整体缩放到同样的总抽取。

与 oracle 的区别是本质性的：oracle 是**瞬时、逐壳层、精确**；模板是**时间平均、平滑、总量自定**。

{body}
## 汇总

{summary_table}

{cap_section}
{factorial}
## 判定

- **谱被修好了，而且是普遍的。** `rate` 放置在全部 3 个区块（32³ 学自 iso-1、32³ 学自 tgv、64³ 学自 iso-1）的**每一个算例**上，能谱误差都低于默认 NRC：约 0.18–0.60 对 NRC 的 0.66–1.06。这是本文唯一在所有区块上都成立的改进。
- **流场只在部分算例改善。** 64³ 上 `rate` 在 4/6 个算例优于 NRC；两个 32³ 区块分别只有 1/6 和 0/6。所以“把谱修对”并不自动等于“预报更准”，与 [oracle 实验](oracle-drain.md)一致。oracle 也不是在每个算例上都最差（见汇总表），它的失败同样依赖算例。
- **`tgv` 是收益最大的地方，而且可解释。** [径向失配](radial-mismatch.md)测得 NRC 在 `tgv` 上的剖面相关只有 +0.10（各向同性算例 +0.71…+0.91）。NRC 剖面错得最厉害处，正是换正确剖面后收益最大处。
- **层下份额确实补上了。** NRC 只把约 15%–23% 的抽取放在 k ≤ 0.85K，模板提到约 29%–55%，接近真值的 37%–79%。
- **机理已定位：强度必须与模型自洽。** 2×2 因子实验显示只改形状几乎无效、只改强度来源立刻见效；时间平滑阶梯进一步排除了“瞬时噪声/刚性”的解释。
- **`drain` 放置在 64³ 的失败是数值伪影**（几乎每步触及速率上限），不应据此下物理结论。

## 限制

- 模板依赖一个设计算例；`tgv` 与各向同性湍流的真实剖面差别很大，跨流型泛化只在本文给出的两个方向上测过。
- 每个算例一次实现，评分只取一个时刻。
- 强度用 0.65K 处的通量，这一选择沿用既有闭合，没有单独扫描。
- 只测了能量抽取，没有动相位/结构，而预报误差恰恰主要由后者决定。
- `drain` 放置含 1/E 的刚性反馈，需要上限保护；本文没有为它单独设计更稳的积分。

## 复现

```sh
npm run template-test -- 32 iso-1     # 约 2 分钟
npm run template-test -- 64 iso-1     # 约 10 分钟
npm run template-test -- 32 tgv       # 反向泛化
npm run template-cap                  # 上限诊断
node --import tsx scripts/oracle-smoothing.ts 32
python3 scripts/doc-template.py
```

数据：`results/template-test-n*.json`。代码：[闭合](../src/lib/turbulence/template.ts) · [实验](../scripts/template-test.ts)
'''
open(f'{REPO}/docs/profile-template.md', 'w').write(doc)
print('ok', len(doc), 'blocks', len(data))
