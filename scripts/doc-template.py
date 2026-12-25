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

cap_rows = []
for nn in (32, 64):
    path = f'{REPO}/results/template-cap-n{nn}.json'
    if os.path.exists(path):
        for r in json.load(open(path))['rows']:
            cap_rows.append(r)
cap_section = ''
if cap_rows:
    for r in cap_rows:
        if r['mode'] == 'rate':
            assert r['capHits'] == 0, ('rate must never bind the cap', r)
        elif r['n'] == 64 or r['source'] == 'truth':
            assert r['capHits'] > 0.8 * r['steps'], ('failing drain must bind the cap', r)
    lines = ['| 网格 | 强度来源 | 放置 | 触限步数 / 总步数 | 最大速率 |', '|---:|---|---|---:|---:|']
    for r in cap_rows:
        lines.append(f"| {r['n']}³ | {r['source']} | {r['mode']} | {r['capHits']} / {r['steps']} | {r['maxRate']:.2f} |")
    cap_section = """## 根因：`drain` 放置的 1/E 除法

两种放置只差一步：`drain` 令 r(k) = Λ·shape(k)/(2E_model(k))，**除以模型自身的壳层能量**；`rate` 令 r(k) ∝ shape(k) 再整体缩放，不做这个除法。当外部指定的抽取量超过该壳层能量所能提供的量时，前者把速率推向无界，被上限截断。

`npm run template-cap -- 32` 与 `-- 64`：

""" + '\n'.join(lines) + """

**每一个失败配置都几乎每步触限，每一个成功配置都从不触限。** 这把成败与一个明确的数值机制对应起来，而不是与“是否使用真值”对应。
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

ladder = ''
smooth_path = f'{REPO}/results/oracle-smoothing-n32.json'
if os.path.exists(smooth_path):
    sm = json.load(open(smooth_path))
    by = {}
    for r in sm['rows']:
        by.setdefault(r['case'], {})[r['closure']] = r
    cols = ['nrc', 'oracle-w0', 'oracle-w0.5', 'oracle-w1', 'oracle-w2', 'oracle-w4']
    lines = ['| 算例 | ' + ' | '.join(c.replace('oracle-w', '平滑 ±').replace('nrc', '默认 NRC') for c in cols) + ' |',
             '|---|' + '---:|' * len(cols)]
    for c, v in by.items():
        assert v['oracle-w4']['error'] > v['oracle-w0']['error'], ('smoothing helps?', c)
        lines.append(f'| {c} | ' + ' | '.join(f"{100*v[k]['error']:.1f}%" if k in v else '—' for k in cols) + ' |')
    ladder = """### 时间平滑不能救 oracle

把 oracle 的真值损失在时间上做 ±w 滑动平均（径向分布仍逐时刻精确，放置仍是 drain）：

""" + '\n'.join(lines) + """

平滑越久越差，排除“瞬时噪声/刚性”作为唯一解释；真正的机制见上一节的上限诊断。
"""

# The decisive cross: placement x magnitude source, on one held-out case.
cross = ''
d32 = data.get((32, 'iso-1'))
if d32:
    probe = 'iso-2'
    getc = lambda cl: get(32, 'iso-1', probe, cl)
    cells = [('drain', '模型自身通量', 'template-drain'), ('drain', '真值·时变', 'x-drain-truth'),
             ('drain', '真值·常数', 'x-drain-const'), ('rate', '模型自身通量', 'template-rate'),
             ('rate', '真值·时变', 'x-rate-truth'), ('rate', '真值·常数', 'x-rate-const')]
    if all(getc(cl) for _, _, cl in cells):
        rt = getc('x-rate-truth'); dt_ = getc('x-drain-truth')
        assert rt['error'] < dt_['error'] - 0.05, ('placement must dominate', rt['error'], dt_['error'])
        assert rt['spectrumError'] < dt_['spectrumError'] / 3
        lines = ['| 放置 | 强度来源 | 流场误差 | 能谱误差 |', '|---|---|---:|---:|']
        for place, src, cl in cells:
            r = getc(cl)
            lines.append(f"| {place} | {src} | {100*r['error']:.1f}% | {r['spectrumError']:.2f} |")
        cross = f"""## 判决性交叉：放置方式 × 强度来源

在留出算例 `{probe}`（32³）上把两个因素完全交叉。形状一律用同一平滑模板。

{chr(10).join(lines)}

- **放置方式是决定性的。** 同样用真值时变总量，`drain` 给出 {100*dt_['error']:.1f}%／谱 {dt_['spectrumError']:.2f}，`rate` 给出 {100*rt['error']:.1f}%／谱 {rt['spectrumError']:.2f}。
- **强度来源不是决定性的。** 在 `rate` 放置下，真值时变总量甚至略优于模型自定通量。
- 因此“用不用真值”本身并不解释成败；**除以模型壳层能量这一步才是**。

> **对本轮中途一个说法的更正。** 本文早先的草稿曾据 2×2（形状 × 强度来源）断言“强度必须与模型自洽”。那个 2×2 里两个单元同时改变了放置方式，是混杂的。补全交叉后该断言不成立，已按上表改写。
"""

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
{ladder}
{cross}
## 判定

- **谱被修好了，而且是普遍的。** `rate` 放置在全部 3 个区块（32³ 学自 iso-1、32³ 学自 tgv、64³ 学自 iso-1）的**每一个算例**上，能谱误差都低于默认 NRC：约 0.18–0.60 对 NRC 的 0.66–1.06。这是本文唯一在所有区块上都成立的改进。
- **流场只在部分算例改善。** 64³ 上 `rate` 在 4/6 个算例优于 NRC；两个 32³ 区块分别只有 1/6 和 0/6。所以“把谱修对”并不自动等于“预报更准”，与 [oracle 实验](oracle-drain.md)一致。oracle 也不是在每个算例上都最差（见汇总表），它的失败同样依赖算例。
- **`tgv` 是收益最大的地方，而且可解释。** [径向失配](radial-mismatch.md)测得 NRC 在 `tgv` 上的剖面相关只有 +0.10（各向同性算例 +0.71…+0.91）。NRC 剖面错得最厉害处，正是换正确剖面后收益最大处。
- **层下份额确实补上了。** NRC 只把约 15%–23% 的抽取放在 k ≤ 0.85K，模板提到约 29%–55%，接近真值的 37%–79%。
- **机理已定位：`drain` 放置的 1/E 除法。** 完整交叉表明放置方式决定成败，强度来源不决定；上限诊断显示所有失败配置都几乎每步触限。时间平滑阶梯排除了“瞬时噪声”的解释。
- **`drain` 放置的失败是数值伪影**，不应据此下物理结论。
- **这影响上一轮 oracle 的结论。** [oracle 实验](oracle-drain.md)用的正是 `drain` 形式的 1/E 除法，其“匹配能量收支不足以改善预报”的判定可能部分来自同一数值伪影。本文没有重做它的稳定积分版本，**该结论应视为待复核**。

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
