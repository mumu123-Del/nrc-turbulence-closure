#!/usr/bin/env python3
"""Writes docs/radial-mismatch.md from results/radial-mismatch.json and results/radial-les.jsonl.

The point of the document is a resolution of an apparent contradiction, so every claim is checked
against the data rather than asserted in prose.
"""
import json, os
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
rad = json.load(open(f'{REPO}/results/radial-mismatch.json'))['runs']
les = [json.loads(l) for l in open(f'{REPO}/results/radial-les.jsonl') if l.startswith('{')]
two = json.load(open(f'{REPO}/results/radial-2d.json'))['results']
pct = lambda v, n=0: f'{100 * v:.{n}f}%'

# ---- the misplacement is general, not a single case
nrc = [r for r in rad if r['closure'] == 'nrc']
good = [r for r in rad if r['closure'] in ('slope', 'edqnm')]
assert len(nrc) >= 9 and len(good) >= 9
assert all(r['drainBelowLayer'] < r['realBelowLayer'] - 0.15 for r in nrc), 'NRC below-layer share'
assert all(r['drainTop'] > r['realTop'] + 0.10 for r in nrc), 'NRC top share'
# In absolute terms per band (share x total). The a-priori field has a fuller tail than a running
# LES, so these overstate the excess; they are reported for comparison between closures only.
for r in rad:
    r['belowAbsolute'] = r['ratio'] * r['drainBelowLayer'] / r['realBelowLayer']
    r['topAbsolute'] = r['ratio'] * r['drainTop'] / r['realTop']
concentration = [r['topAbsolute'] / r['belowAbsolute'] for r in nrc]
assert all(c > 2 for c in concentration), concentration
assert min(r['belowAbsolute'] for r in nrc) < 0.7, 'no under-removal below the layer'
assert max(r['belowAbsolute'] for r in nrc) > 1.5
assert min(r['correlation'] for r in good) > max(r['correlation'] for r in nrc if r['case'] == 'tgv')
assert all(r['ratio'] > 1.5 for r in nrc)
assert all(r['drainBelowLayer'] / r['realBelowLayer'] < 0.6 for r in nrc)
assert all(r['drainTop'] / r['realTop'] > 1.25 for r in nrc)
below = [r['drainBelowLayer'] / r['realBelowLayer'] for r in nrc]
top = [r['drainTop'] / r['realTop'] for r in nrc]

# ---- scaling the total does not move the mid band
by = {(r['case'], r['K'], r['closure']): r for r in les}
gains = {'iso-1': {10: 'nrc:0.31', 21: 'nrc:0.23'}, 'iso-2': {21: 'nrc:0.24'}}
checks = []
for case, ks in gains.items():
  for K, spec in ks.items():
      if (case, K, spec) not in by:
          continue
      plain, scaled = by[(case, K, 'nrc')], by[(case, K, spec)]
      mid = lambda r: sum(x['mid'] for x in r['rows'][2:]) / max(1, len(r['rows']) - 2)
      checks.append({
          'case': case, 'K': K, 'n': plain['n'], 'spec': spec,
          'midPlain': mid(plain), 'midScaled': mid(scaled),
          'specPlain': plain['rows'][-1]['spectrumError'], 'specScaled': scaled['rows'][-1]['spectrumError'],
          'tailPlain': plain['rows'][-1]['tail'], 'tailScaled': scaled['rows'][-1]['tail'],
          'errorPlain': plain['rows'][-1]['error'], 'errorScaled': scaled['rows'][-1]['error'],
      })
assert checks, 'no scaled runs'
for c in checks:
    assert abs(c['midScaled'] - c['midPlain']) < 0.03, c
    assert abs(c['tailScaled'] - 1) < abs(c['tailPlain'] - 1), c
    assert c['specScaled'] < c['specPlain'] - 0.3, c
reference = [r for r in les if r['closure'] == 'slope']
mid = lambda r: sum(x['mid'] for x in r['rows'][2:]) / max(1, len(r['rows']) - 2)
shape = [(v['case'], v['n'], mid(v)) for v in reference]
assert all(m < 1.0 for _, _, m in shape), shape
coarse = {(r['case'], r['n']): mid(r) for r in les if r['closure'] == 'none'}
assert coarse[('iso-1', 32)] > 1.3 and coarse[('iso-1', 64)] < 1.1

# ---- two dimensions: the same comparison on the invariant that actually cascades there
assert len(two) >= 3
# ---- the contrast survives a change of weighting, so the two dimensions can be compared on
# ---- the same invariant (enstrophy) rather than each on its own
for r in nrc:
    assert r['realBelowLayerEnstrophy'] > 0.3 and r['drainBelowLayerEnstrophy'] < 0.2, r
    assert r['drainTopEnstrophy'] / r['realTopEnstrophy'] > 1.15, r
    assert r['drainBelowLayerEnstrophy'] / r['realBelowLayerEnstrophy'] < 0.5, r
three_below_z = [r['realBelowLayerEnstrophy'] for r in nrc]
three_drain_z = [r['drainBelowLayerEnstrophy'] for r in nrc]
separated = [r for r in two if r['flow'] in ('forced', 'decay')]
two_top_z = [r['lossTop'] for r in separated]
two_top_ratio = [r['drainTop'] / r['lossTop'] for r in separated if r['lossTop'] > 0]
assert all(0.5 < v < 1.2 for v in two_top_ratio), two_top_ratio
assert max(two_top_z) > 0.8 and max(three_below_z) > 0.5

assert separated and all(r['lossTop'] > 0.8 for r in separated)
assert all(abs(r['lossBelowLayer']) < 0.15 for r in separated)
# With the forcing inside the resolved range the true loss is less concentrated.
mixed = [r for r in two if r['flow'] == 'small' and r['K'] > 21]
assert mixed and all(r['lossTop'] < 0.6 for r in mixed)
for r in two:
    # The return term makes the below-layer drain negative (a net gain) in the degenerate
    # small-scale-forced case, where the forcing sits at the cutoff; the magnitude stays small.
    assert abs(r['drainBelowLayer']) < 0.55, r
    assert abs(r['energyDrain']) < 1e-12 * max(1.0, abs(r['totalLoss'])), r   # energy neutral
degenerate = [r for r in two if r['flow'] == 'small' and r['K'] == 21]
assert degenerate and degenerate[0]['drainBelowLayer'] < -0.4
two_top = [r['lossTop'] for r in separated]
two_drain = [r['drainTop'] for r in separated]
shown = [r for r in two if r['K'] == 42]
assert len(shown) >= 3 and len(two) >= 9
two_table = ['| 流动 | 种子 | 拟能总量比 | 层下份额（真值） | 层下份额（NRC） | 顶端 3 壳（真值） | 顶端 3 壳（NRC） |',
             '|---|---:|---:|---:|---:|---:|---:|']
for r in shown:
    two_table.append(f"| {r['flow']} | {r['seed']} | {r['ratio']:.2f} | {r['lossBelowLayer']:.2f} | "
                     f"{r['drainBelowLayer']:.2f} | {r['lossTop']:.2f} | {r['drainTop']:.2f} |")
two_table = '\n'.join(two_table) + f'\n\n（表中为 K = 42；K = 21 与 63 的 {len(two) - len(shown)} 行在 `results/radial-2d.json` 里，断言覆盖全部 {len(two)} 行。净能量抽取全部小于 {max(abs(r["energyDrain"]) for r in two):.1e}。）'

# ---- tables
def a_priori_table(closure):
    rows = [r for r in rad if r['closure'] == closure]
    out = ['| 算例 | K | 总量比 | 层下份额 真值 | 层下份额 闭合 | 顶端 3 壳 真值 | 顶端 3 壳 闭合 | 剖面相关 |',
           '|---|---:|---:|---:|---:|---:|---:|---:|']
    for r in rows:
        out.append(f"| {r['case']} | {r['K']} | {r['ratio']:.2f} | {r['realBelowLayer']:.2f} | {r['drainBelowLayer']:.2f} | "
                   f"{r['realTop']:.2f} | {r['drainTop']:.2f} | {r['correlation']:+.2f} |")
    return '\n'.join(out)

les_table = ['| 算例 | 网格 | 闭合 | 流场误差 | 谱误差 | 顶端能量比 (k>0.75K) | **层下能量比 (0.5K–0.8K)** |', '|---|---:|---|---:|---:|---:|---:|']
order = ['none', 'nrc', 'nrc:0.31', 'nrc:0.23', 'nrc:0.24', 'slope', 'edqnm']
for r in sorted(les, key=lambda r: (r['case'], -r['K'], order.index(r['closure']) if r['closure'] in order else 99)):
    m = sum(x['mid'] for x in r['rows'][2:]) / max(1, len(r['rows']) - 2)
    last = r['rows'][-1]
    label = {'none': '不加闭合', 'slope': '斜率闭合', 'edqnm': '在线 EDQNM'}.get(r['closure'], r['closure'])
    les_table.append(f"| {r['case']} | {r['n']}³ | {label} | {last['error']:.3f} | {last['spectrumError']:.3f} | {last['tail']:.2f} | **{m:.2f}** |")
les_table = '\n'.join(les_table)

checks_table = ['| 算例 | 网格 | gain | 层下能量比（原） | 层下能量比（缩放后） | 顶端能量比（原 → 缩放后） | 谱误差（原 → 缩放后） |', '|---|---:|---:|---:|---:|---:|---:|']
for c in checks:
    checks_table.append(f"| {c['case']} | {c['n']}³ | {c['spec'].split(':')[1]} | {c['midPlain']:.2f} | {c['midScaled']:.2f} | "
                        f"{c['tailPlain']:.2f} → {c['tailScaled']:.2f} | {c['specPlain']:.2f} → {c['specScaled']:.2f} |")
checks_table = '\n'.join(checks_table)

doc = f'''# 抽取过多与能量堆积并不矛盾：闭合把阻尼放错了位置

两份文档给出了看似相反的结论：[三维次网格传输](subgrid-3d.md)先验测得 NRC 取走的能量是真实次网格损失的 1.9–4.9 倍（**太多**），而[三维能量堆积](layer-order-3d.md)后验看到能量在截断前堆积（**不够**）。本文用同一批 128³ 数据说明，两者是同一个缺陷的两个侧面：**总量偏大，且径向分布错误。**

## 数据

真值是 128³ DNS 在截断 K 处逐壳层的精确次网格损失 L(k)，不含任何模型（`results/subgrid/<case>.json`）。对照是把各闭合 freshly 作用在同一截断场上、逐壳层的抽取率（`results/subgrid/apriori.jsonl`）。两者同单位、同时刻，窗口与 [subgrid-3d.md](subgrid-3d.md) 相同。分析脚本：`scripts/radial-mismatch.py`，结果 `results/radial-mismatch.json`。

“层下”指 k ≤ 0.85K，即 p = 8 的吸收层剖面 (k/K)^16 几乎不起作用的区域。

### NRC

{a_priori_table('nrc')}

### 斜率闭合（对照）

{a_priori_table('slope')}

### 在线 EDQNM（对照）

{a_priori_table('edqnm')}

## 结论

- **NRC 在层下几乎不抽取。** 真实损失有 {pct(min(r['realBelowLayer'] for r in nrc))}–{pct(max(r['realBelowLayer'] for r in nrc))} 发生在 k ≤ 0.85K，NRC 在那里只放了它总抽取的 {pct(min(r['drainBelowLayer'] for r in nrc))}–{pct(max(r['drainBelowLayer'] for r in nrc))}，即真值的 {min(below):.2f}–{max(below):.2f} 倍。
- **顶端则严重过量。** 最后三个壳层里 NRC 放了总抽取的 {pct(min(r['drainTop'] for r in nrc))}–{pct(max(r['drainTop'] for r in nrc))}，真值是 {pct(min(r['realTop'] for r in nrc))}–{pct(max(r['realTop'] for r in nrc))}，即 {min(top):.1f}–{max(top):.1f} 倍。
- 因此**后验的堆积发生在层下**（那里该抽的没抽），**先验的过量发生在顶端**（那里抽得太多）。两个观测针对的是不同的壳层，并不冲突。
- 折算成每个波段的绝对倍数（份额 × 总量比）后，方向随截断变化：**粗截断（K = 10）时层下抽取不足**（{min(r['belowAbsolute'] for r in nrc if r['K'] == 10):.2f}–{max(r['belowAbsolute'] for r in nrc if r['K'] == 10):.2f} 倍），细截断（K = 21）时过量（{min(r['belowAbsolute'] for r in nrc if r['K'] == 21):.2f}–{max(r['belowAbsolute'] for r in nrc if r['K'] == 21):.2f} 倍）。但**顶端始终是层下的 {min(concentration):.1f}–{max(concentration):.1f} 倍**，这个集中度与截断和算例都无关。先验场尾部比运行中的更满，绝对倍数偏高，只适合闭合之间比较。
- 粗截断下层下抽取不足，正是后验看到堆积的位置。
- 剖面形状是最干净的判据：斜率闭合与 EDQNM 的相关系数最低也有 {min(r['correlation'] for r in good):+.2f}，NRC 在 TGV 上只有 {min(r['correlation'] for r in nrc):+.2f}。
- 这解释了[上一轮](order-control.md)的现象：降低 p 之所以减轻堆积，是因为它把阻尼向层下铺开，正好补上缺失的那部分；p 降到 1 时铺得过头，连可分辨段也被削掉。

## 预言与检验：把总量调对，堆积不会消失

如果缺陷是错置而非总量，那么**把 NRC 的总抽取缩放到与真值相等，层下堆积应当基本不变**。用 `nrc:<gain>`（缩放 r₀，不改剖面）检验，gain 取先验总量比的倒数：

{checks_table}

- 层下能量比几乎不动：{', '.join(f"{c['midPlain']:.2f} → {c['midScaled']:.2f}" for c in checks)}。预言成立。
- 顶端能量比向 1 靠拢，谱误差大幅下降（{', '.join(f"{c['specPlain']:.2f} → {c['specScaled']:.2f}" for c in checks)}）。说明**总量确实也偏大**，缩放修好了顶端，但修不了层下。
- 形状正确的闭合把层下能量比压到 1 以下：{', '.join(f"{c} {n}³：{m:.2f}" for c, n, m in shape)}。
- 需要说明的是，**层下过量只在粗网格上明显**：iso-1 的 32³ 上不加闭合为 {coarse[('iso-1', 32)]:.2f}，64³ 上只有 {coarse[('iso-1', 64)]:.2f}。缩放检验在两种网格上都成立，但堆积本身在 64³ 已经很小。

完整 LES 结果（`npm run subgrid-3d -- les iso-1 64 none nrc nrc:0.23 slope edqnm`）：

{les_table}

层下能量比一列是本文新加的指标（0.5K–0.8K 的能量与同截断 DNS 之比），此前只有 0.75K 以上的 `tail`，那一段恰好落在吸收层内，看不出层下的问题。

## 二维：同一个剖面为什么在那里是对的

三维的结论自然引出一个问题：同一个 p = 8 的剖面在二维工作得很好（[基准检验](turbulence.md)），是否也有错置？

二维级串的是拟能，而 NRC 在那里**按构造是能量中性的**（归还项使净能量抽取为零，实测最大 {max(abs(r['energyDrain']) for r in two):.1e}），所以只能按拟能比较——这也正是该闭合设计要移除的量。用 512² DNS 与其截断场算出精确的次网格拟能损失（`scripts/radial-2d.ts`）：

{two_table}

- 在强迫远离截断的两类流动（大尺度强迫、自由衰减）里，二维真实的拟能损失**本来就集中在最顶端**：顶端 3 个壳层占 {min(two_top):.2f}–{max(two_top):.2f}，层下份额在 ±0.15 以内甚至为负（那里净得拟能）。
- 小尺度强迫是例外：强迫波数 20 落在可分辨范围内，K = 42 与 63 时顶端份额降到 {min(r['lossTop'] for r in mixed):.2f}，与三维的上端重叠。所以这个对比只在强迫与截断分离良好时成立。
- NRC 的抽取同样集中在顶端（{min(two_drain):.2f}–{max(two_drain):.2f}），层下份额的绝对值不超过 {max(abs(r['drainBelowLayer']) for r in two):.2f}。
- 一个例外要说明：小尺度强迫在 K = 21 时（强迫波数 20 紧贴截断，即[基准检验](turbulence.md)记录的退化情形），层下份额为 {degenerate[0]['drainBelowLayer']:.2f}，即能量归还项在那里净**注入**拟能。该配置下级串测不出来、闭合靠下限运行，剖面本身没有意义。
- **所以在二维（强迫与截断分离良好时），顶端集中不是缺陷而是正确答案**；在三维，同样的集中是缺陷，因为那里真实的能量损失有 {pct(min(r['realBelowLayer'] for r in nrc))}–{pct(max(r['realBelowLayer'] for r in nrc))} 发生在层下。
- 二维的拟能总量比也有 {min(r['ratio'] for r in two):.1f}–{max(r['ratio'] for r in two):.1f}，即同样"总量偏大"，但预报仍然准确。这与三维的缩放检验一致：**放对位置比总量准确更重要。**
- **后续修正。** [精确施加真实抽取](oracle-exact.md)的重做表明这句话要限定：位置与总量都要对，而且在粗网格上总量本身只有 64%–94% 是**可施加**的（真值抽取超过该壳层现有能量时只能把它抽空）。单改总量不动层下堆积（本文），单改位置而总量不可达则会抽空壳层（该文）。

### 换成同一个不变量后，对比依然成立

上面的三维数字按能量加权，二维按拟能加权，权重不同。把三维的每个壳层也乘上 k²（壳层内 k² 近似常数，因此这一步是精确到该近似的），两边就都落在**拟能**上：

| 量 | 三维（4 算例 × 3 截断） | 二维（强迫与衰减） |
|---|---|---|
| 真实损失的层下份额 | {min(three_below_z):.2f}–{max(three_below_z):.2f} | ≈ 0（±0.15） |
| NRC 抽取的层下份额 | {min(three_drain_z):.2f}–{max(three_drain_z):.2f} | ≈ 0 |
| 真实损失的顶端 3 壳份额 | {min(r['realTopEnstrophy'] for r in nrc):.2f}–{max(r['realTopEnstrophy'] for r in nrc):.2f} | {min(two_top_z):.2f}–{max(two_top_z):.2f} |
| NRC 顶端份额 / 真值 | {min(r['drainTopEnstrophy'] / r['realTopEnstrophy'] for r in nrc):.2f}–{max(r['drainTopEnstrophy'] / r['realTopEnstrophy'] for r in nrc):.2f} 倍 | {min(two_top_ratio):.2f}–{max(two_top_ratio):.2f} 倍 |
| NRC 层下份额 / 真值 | {min(r['drainBelowLayerEnstrophy'] / r['realBelowLayerEnstrophy'] for r in nrc):.2f}–{max(r['drainBelowLayerEnstrophy'] / r['realBelowLayerEnstrophy'] for r in nrc):.2f} 倍 | — |

**所以"二维集中、三维分散"不是权重造成的假象**：在同一个不变量下，三维真实的级串损失仍有 {min(three_below_z):.0%}–{max(three_below_z):.0%} 发生在吸收层以下，二维则几乎全部（顶端三壳 {min(two_top_z):.2f}–{max(two_top_z):.2f}）发生在顶端。NRC 的层下份额只有真值的 {min(r['drainBelowLayerEnstrophy'] / r['realBelowLayerEnstrophy'] for r in nrc):.0%}–{max(r['drainBelowLayerEnstrophy'] / r['realBelowLayerEnstrophy'] for r in nrc):.0%}，顶端则是真值的 {min(r['drainTopEnstrophy'] / r['realTopEnstrophy'] for r in nrc):.1f}–{max(r['drainTopEnstrophy'] / r['realTopEnstrophy'] for r in nrc):.1f} 倍。

换成拟能加权后，顶端的过量比能量加权时温和（{min(r['drainTopEnstrophy'] / r['realTopEnstrophy'] for r in nrc):.2f}–{max(r['drainTopEnstrophy'] / r['realTopEnstrophy'] for r in nrc):.2f} 倍，能量加权为 {min(r['topAbsolute'] / r['belowAbsolute'] for r in nrc):.1f} 倍以上的集中度），**层下不足才是两种权重下都稳健的信号**。

（二维无法按能量做同样的分解：它的净能量损失本就接近零，份额没有定义，脚本里表现为远大于 1 或负的数值。）

## 这没有解决什么

- 只诊断了 NRC 的径向错置，并证明"调总量"不是解法。**没有提出新的闭合**；形状正确的两个对照（斜率闭合、在线 EDQNM）来自[另一份研究](subgrid-3d.md)。
- 本文只给出诊断，没有据此构造按真实损失剖面成形的层。三参数（强度 r(K)、起点、曲率 p）的独立扫描由 `scripts/layer-scan.ts` 与 `src/lib/turbulence/layer2.ts` 在做，结果见 `results/layer-scan-n32.json`；本文的结论为它提供了判据：应当以“层下份额接近真值”为目标，而不是只调总量。
- 先验比较作用在真值场上，其尾部比粗网格运行中的更满，所以总量比会偏高（这一点 [subgrid-3d.md](subgrid-3d.md) 已说明）。本文用的是同一批数，因此各闭合之间的比较不受影响。
- 三维四种流动、K = 10/14/21；二维三种流动、K = 21/42/63。两个维度已在同一不变量（拟能）下比较，见上。
- 每种设置一次实现，没有误差棒。

## 复现

```sh
python3 scripts/radial-mismatch.py            # 先验径向对比，约 2 秒
npm run subgrid-3d -- les iso-1 32 none nrc nrc:0.31 slope edqnm
npm run subgrid-3d -- les iso-1 64 none nrc nrc:0.23 slope edqnm
npm run subgrid-3d -- les iso-2 64 nrc nrc:0.24 slope
npm run radial-2d -- forced 2               # 二维的拟能径向对比
python3 scripts/doc-radial-mismatch.py
```

`nrc:<gain>` 由本轮加入 `closure3()`；不带参数时行为与之前完全一致。LES 输出新增 `mid` 字段。
'''
open(f'{REPO}/docs/radial-mismatch.md', 'w').write(doc)
print('ok', len(doc))
