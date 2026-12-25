#!/usr/bin/env python3
"""Writes docs/return-energy.md from results/return-energy-*.jsonl. Run from the repository root."""
import json, os, math
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
load = lambda name: [json.loads(l) for l in open(f'{REPO}/results/{name}') if l.startswith('{')]
profiles = load('return-energy-profiles.jsonl')
cross = load('return-energy-cross.jsonl')
forecast = load('return-energy-forecast.jsonl')
magnitude = json.load(open(f'{REPO}/results/return-energy-magnitude.json'))
assert 0 < magnitude['atCutoff'] < 0.01 and magnitude['returnOverProfileAt06'] > 1

def at(run, fraction):
    p = min(run['profile'], key=lambda x: abs(x['fraction'] - fraction))
    return p

def row(run, label):
    vals = ' | '.join(f"{at(run, f)['ratio']:.2f}" for f in (0.62, 0.81, 0.90, 0.95))
    peak = max(run['profile'], key=lambda x: x['ratio'])
    return f"| {label} | {run['samples']} | {vals} | {peak['ratio']:.2f}（{peak['fraction']:.2f}） |"

twod = {r['returnEnergy']: r for r in profiles if r['dimension'] == 2}
threed = {r['returnEnergy']: r for r in profiles if r['dimension'] == 3}
assert len(twod) == 2 and len(threed) == 2, (twod.keys(), threed.keys())
# The conjecture: switching the return changes the sign of the speed profile.
d2 = abs(at(twod[True], 0.90)['ratio'] - at(twod[False], 0.90)['ratio'])
d3 = abs(at(threed[True], 0.90)['ratio'] - at(threed[False], 0.90)['ratio'])
assert d2 < 0.03 and d3 < 0.03, (d2, d3)
assert at(twod[True], 0.90)['ratio'] > 1.4 and at(threed[True], 0.90)['ratio'] < 0.8
factorial = '\n'.join([
    '| 算例 | 样本 | k/K = 0.62 | 0.81 | 0.90 | 0.95 | 最大 |',
    '|---|---:|---:|---:|---:|---:|---:|',
    row(twod[True], '二维受迫，归还 开'),
    row(twod[False], '二维受迫，归还 关'),
    row(threed[False], '三维 Taylor–Green，归还 关（原设置）'),
    row(threed[True], '三维 Taylor–Green，归还 开'),
])

decay = next((r for r in cross if r['dimension'] == 2), None)
forced3 = [r for r in cross if r['dimension'] == 3]
assert decay is not None and at(decay, 0.90)['ratio'] > 1.8
cross_rows = [f"| 二维衰减 | {decay['samples']} | {at(decay, 0.62)['ratio']:.2f} | {at(decay, 0.81)['ratio']:.2f} | {at(decay, 0.90)['ratio']:.2f} | {at(decay, 0.95)['ratio']:.2f} |"]
for r in forced3:
    assert r.get('finite', True), 'the 3-D forced run diverged'
    cross_rows.append(f"| 三维受迫，归还 {'开' if r['returnEnergy'] else '关'} | {r['samples']} | {at(r, 0.62)['ratio']:.2f} | {at(r, 0.81)['ratio']:.2f} | {at(r, 0.90)['ratio']:.2f} | {at(r, 0.95)['ratio']:.2f} |")
cross_table = '\n'.join(['| 算例 | 样本 | 0.62 | 0.81 | 0.90 | 0.95 |', '|---|---:|---:|---:|---:|---:|'] + cross_rows)
forced3_text = ''
if forced3:
    f3 = forced3[0]
    forced3_text = (f"三维受迫（64³、K = 21、ν = 0.006，t = 15–30，{f3['samples']} 个样本）的比值在 0.90K 处是 {at(f3, 0.90)['ratio']:.2f}，"
                    f"变化范围 {min(x['ratio'] for x in f3['profile']):.2f}–{max(x['ratio'] for x in f3['profile']):.2f}。")
    if at(f3, 0.90)['ratio'] < 0.85:
        forced3_text += "**它仍然下降**，所以受迫/衰减也不是原因。"
    else:
        forced3_text += "它不再明显下降，所以受迫/衰减至少有一部分影响。"

on, off, paired = forecast
assert paired['t'] < -3 and paired['offBetter'] >= 30
assert on['correlation'] < 1 and abs(on['correlation'] - off['correlation']) < 0.01
assert on['energyBias'] > off['energyBias']

# Does the assumed speed exponent account for the difference?
def entrance(run):
    """Fraction of the first shell at or above 0.6K, where the profile is normalised to 1."""
    return min(x['fraction'] for x in run['profile'] if x['fraction'] >= 0.6)

def reweight(run, gamma):
    k0 = entrance(run)
    return [(x['fraction'], x['ratio'] * (k0 / x['fraction']) ** gamma) for x in run['profile']]
r2 = reweight(twod[True], 2 / 3)
r3 = reweight(threed[False], -2 / 3)
def pick(series, f):
    return min(series, key=lambda p: abs(p[0] - f))[1]
assert pick(r2, 0.90) > 1.1 and pick(r3, 0.90) < 0.95, (pick(r2, 0.90), pick(r3, 0.90))
exponent_table = '\n'.join([
    '| k/K | 二维实测 | 二维若 γ = 2/3 | 三维实测（γ = 2/3） | 三维若 γ = 0 |',
    '|---:|---:|---:|---:|---:|',
] + [f"| {f:.2f} | {pick([(x['fraction'], x['ratio']) for x in twod[True]['profile']], f):.2f} | {pick(r2, f):.2f} | {pick([(x['fraction'], x['ratio']) for x in threed[False]['profile']], f):.2f} | {pick(r3, f):.2f} |" for f in (0.81, 0.90, 0.95)])

doc = f'''# 能量归还项与二维、三维速度剖面的差异

[自洽吸收层](absorbing-layer.md)留下一个测量：吸收层内的局部级流速度 s = Π/I 在二维**上升**（峰值是入口的 1.93 倍），在三维**下降**（0.90K 处 0.67 倍）。当时给了一个猜想：二维闭合把吸收的能量全额归还给可分辨尺度、三维没有，所以速度剖面的符号不同。

**先更正一处。** 早先版本说“两个维度上相反的吸收偏差正来自速度剖面”。这是循环论证：统计稳态下 LES 有精确的收支恒等式 Π(k) = Σ_{{|k'|>k}} 2(r + ν|k'|² + μ)|ω̂|²，所以用实测 s = Π/I 代入衰减公式必然重现实测衰减，符号当然对得上。**速度剖面是一个可测的差异，不是偏差符号的解释。**（更正来自并行会话的 `scripts/flux-budget.ts` 与 `docs/absorbing-layer.md` 的对应一节。）下面的实验检验的是“速度剖面为什么随维度不同”这个测量问题本身。

这份文档用两组实验检验那个猜想，并报告一个附带发现。**猜想被否证了。**

## 检验一：2×2 因子实验

给两个闭合各加一个开关（`returnEnergy`）：关掉时阻尼率就是原来的吸收层 r₀(k/K)^{{2p}}；打开时再加一项把吸走的能量还回去。二维原有的设置是"开"，三维原有的设置是"关"——两者本来就不同，这正是猜想的内容。

如果猜想成立，只要把开关对调，速度剖面的符号就该跟着翻转，与维度无关。

{factorial}

- 二维：开与关的剖面**逐点相同**（0.90K 处 {at(twod[True], 0.90)['ratio']:.2f} 对 {at(twod[False], 0.90)['ratio']:.2f}）。
- 三维：开与关也**逐点相同**（0.90K 处 {at(threed[True], 0.90)['ratio']:.2f} 对 {at(threed[False], 0.90)['ratio']:.2f}）。
- 归还项的量级：r(k) 里它是 −r₀·returned·k²，而 returned = Σ profile·z/k² / Σ z。在强迫流动的稳态里实测，它把截断处的阻尼只抵掉 {100*magnitude['atCutoff']:.2f}%；但在 0.6K 处纯 profile 只有 {magnitude['profileAt06']:.1e}，归还项在那里是它的 {magnitude['returnOverProfileAt06']:.0f} 倍，足以把吸收变成增长。所以这个试验并非无足轻重，只是它对速度剖面的形状没有可见影响。

**结论：归还项不是原因。** 符号完全跟着维度走，不跟着开关走。

## 检验二：受迫还是衰减

另一个可疑的差别是流动类型：二维那一格用的是受迫的统计稳态（强迫 k = 4，摩擦 μ = 0.1），三维那一格是衰减的 Taylor–Green 涡。于是补了两格交叉：

{cross_table}

- 二维**衰减**照样上升，而且比受迫上升得更多（0.90K 处 {at(decay, 0.90)['ratio']:.2f} 对 {at(twod[True], 0.90)['ratio']:.2f}）。
- {forced3_text}

所以"受迫还是衰减"也不是那个符号的来源。

## 检验三：把归还项关掉，预报是变好还是变坏

顺手做一个消融：在[基准检验](turbulence.md)的同一批 42 个样本上，对比归还项开与关。

| | 归还 开（原设置） | 归还 关 |
|---|---:|---:|
| 预报误差 | {100*on['error']:.3f}% | **{100*off['error']:.3f}%** |
| 与 DNS 的相关系数 | {on['correlation']:.4f} | {off['correlation']:.4f} |
| 可分辨能量偏差 | {100*on['energyBias']:+.2f}% | {100*off['energyBias']:+.2f}% |
| 高波数（k > 0.75·32）能量 / DNS | {on['tailRatio']:.3f} | {off['tailRatio']:.3f} |
| 逐流动误差 | {'、'.join(f"{k} {100*v:.2f}%" for k,v in on['perFlow'].items())} | {'、'.join(f"{k} {100*v:.2f}%" for k,v in off['perFlow'].items())} |

配对统计（同一初场逐对比较）：

- 平均差（关 − 开）= {100*paired['meanDifference']:+.3f} 个百分点 ± {100*paired['standardError']:.3f}，**t = {paired['t']:.2f}**。
- **42 个样本里有 {paired['offBetter']} 个在关掉归还项后误差更小。**

所以关掉归还项让预报**略微但显著地变好**。四类流动都变好，但幅度与流动的误差量级相关：小尺度强迫改善最多（{100*on['perFlow']['small']:.2f}% → {100*off['perFlow']['small']:.2f}%），β 平面几乎不变（{100*on['perFlow']['beta']:.2f}% → {100*off['perFlow']['beta']:.2f}%）。

**机制没有找到。** 两条自然的解释都被数据排除：

- 不是总能量：关掉后能量偏差从 {100*on['energyBias']:+.2f}% 变成 {100*off['energyBias']:+.2f}%，离 DNS 更远了，误差却更小。
- 不是高波数能量：关掉后 k > 0.75·32 的能量份额从 {on['tailRatio']:.3f} 降到 {off['tailRatio']:.3f}（DNS 为 1），也更远了。
- 也不是平凡的振幅效应：相关系数同样略微升高（{on['correlation']:.4f} → {off['correlation']:.4f}）。

一个可能的理解是：归还项把能量还到**低波数**（负的阻尼率出现在小 k），而这些能量并不在真值应有的相位上；但这一轮没有做相位或双向谱的测量。

**要不要关掉它？** 数据在二维、这 42 个样本上支持关掉。但归还项是 NRC 的守恒命题（[turbulence.md](turbulence.md)）的一部分，而且三维的默认本来就是关的、没测过二维护之后的其它性质（例如长期稳定性）。在更大的系综和三维里复验之前，代码里保留默认"开"，而把结论如实写在这里。

## 还剩下什么

四项候选都排除了或只解释了一部分（归还项、受迫/衰减、能量水平、速度指数），而符号仍然稳定地跟着维度。**这不是对吸收偏差符号的解释**（见开头的更正），只是一个尚未解释的测量事实。剩下的差别只有两处，都在数学而不是设置上：

1. **级串的量不同**：二维是拟能（I = k³E），三维是能量（I = kE）。
2. **闭合假定的速度指数不同**：二维 γ = 0（速度为常数），三维 γ = 2/3（速度 ∝ k^{{2/3}}）。测到的剖面是"实测速度除以 (k/K)^γ"再归一的结果——所以"二维上升、三维下降"等价于：真实的局部速度在二维长得**快于** k⁰，在三维长得**慢于** k^{{2/3}}。

   这个候选可以**只用已有数据**判定：把两边都换算到同一个指数下再比。

{exponent_table}

   换算后二维仍在 1 以上、三维仍在 1 以下（0.90K 处 {pick(r2, 0.90):.2f} 对 {pick(r3, 0.90):.2f}）。所以指数假设把差距缩小了一些（三维从 0.67 抬到 {pick(r3, 0.90):.2f}，二维从 1.63 降到 {pick(r2, 0.90):.2f}），但**没有消掉符号**。

两项数学上的差别都只解释了一部分，所以下一步没有一键可做的判定实验。可做的有两条：(a) 在一个**两种不变量都守恒**的低维流动里做同一测量，看符号跟着哪个量；(b) 直接测层内的谱斜率，与"局地平衡假设下的 s(κ)"对比，看模型在哪一步失效。两条都写进了 [HANDOFF](HANDOFF.md)。

## 限制

- 三维那一格是 64³、Re = 1600 的单一流动、单一实现；二维是三条 DNS 的时间平均。
- 预报消融只用二维的四类流动、42 个样本。三维的预报意义没有测（没有三维的基准预报）。
- 三维受迫那一格只做了 30 个时间单位、单个种子。
- 这一轮完全回避了 128³ 的空间分辨率问题：64³ 没有惯性区（见 [HANDOFF](HANDOFF.md) 的成本记录）。

## 复现

```sh
npm run return-energy -- profiles    # 2×2 因子实验，约 3.5 分钟
npm run return-energy -- cross       # 二维衰减 + 三维受迫，约 8 分钟
npm run return-energy -- forecast    # 预报消融，约 1 分钟
npm run return-energy -- magnitude   # 归还项相对吸收层有多大，约 20 秒
python3 scripts/doc-return-energy.py # 重新生成本文
```

代码：[实验脚本](../scripts/return-energy.ts) · [二维闭合](../src/lib/turbulence/closures.ts) · [三维闭合](../src/lib/turbulence/solver3.ts) · 数据在 `results/return-energy-*.jsonl`
'''
open(f'{REPO}/docs/return-energy.md', 'w').write(doc)
print('wrote docs/return-energy.md', len(doc), 'chars')
