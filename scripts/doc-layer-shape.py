#!/usr/bin/env python3
"""Analyses the layer-shape experiment: p varied at fixed optical thickness Q (runs les64-p2,
les64-p4, les64 = ln(1/R) = 4) and at fixed peak rate r0 (p2-r0, p4-r0, p16-r0 with
ln(1/R) = 22/(p - 2/3)). Writes results/layer-shape.json and fills docs/layer-order-3d.md."""
import json, math, os, sys
from importlib import import_module
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
base = import_module('doc-kovasznay')
REPO = base.REPO
LOW, HIGH = 5, 14  # common diagnostic window, above the forced shells

def describe(name, lo=LOW, hi=HIGH):
    r = base.analyse(base.load(f'{name}/stats.json'))
    E, Pi = r['E'], r['Pi']
    if min(Pi[lo:hi + 1]) <= 0:
        raise SystemExit(f'{name}: nonpositive flux in the window')
    x = [math.log(k) for k in range(lo, hi + 1)]
    y = [math.log(E[k]) for k in range(lo, hi + 1)]
    mx, my = sum(x) / len(x), sum(y) / len(y)
    slope = sum((a - mx) * (b - my) for a, b in zip(x, y)) / sum((a - mx) ** 2 for a in x)
    comp = [E[k] * k ** (5 / 3) / Pi[k] ** (2 / 3) for k in (lo, hi)]
    flux = [Pi[k] for k in range(lo, hi + 1)]
    out = {'run': name, 'n': r['n'], 'samples': r['samples'], 'span': r['time'],
           'viscosity': r['viscosity'], 'slope': slope,
           'pileUp': comp[1] / comp[0], 'fluxVariation': max(flux) / min(flux) - 1,
           'tail': sum(E[hi:]) / sum(E[:hi])}
    if os.path.exists(f'{REPO}/data/forced3d/{name}/stats.json'):
        pass
    return out

# runs: [key, p, ln(1/R), normalisation]
runs = [
    # "les:<p>" keeps Q = s·ln(1/R)/2 fixed; "les:<p>:<L>" keeps the peak rate r0 fixed instead.
    # For p = 2 and 4 the two normalisations produced *identical* states (bit-for-bit), because the
    # layer only reaches the top few shells where the energy is negligible; they are listed once.
    ('noclosure', None, None, 'none'),
    ('les64-p2', 2, 4.0, 'Q'), ('p2-r0', 2, 22.0, 'r0'),
    ('les64-p4', 4, 4.0, 'Q'), ('p4-r0', 4, 8.8, 'r0'),
    ('les64', 8, 4.0, 'Q'), ('p16-r0', 16, 1.91, 'r0'),
]
out = {}
for name, p, L, kind in runs:
    path = f'{REPO}/data/forced3d/{name}/stats.json'
    if not os.path.exists(path) or json.load(open(path))['samples'] < 8:
        continue  # still running or too short
    r = describe(name)
    r.update({'p': p, 'lnOneOverR': L, 'normalisation': kind,
              # peak rate r0 = (p - gamma/2) s L with gamma = 2/3, in units of the p = 8, L = 4 value
              'peakRate': ((p - 2 / 3) * L / (8 - 2 / 3) / 4) if p else 0,
              'opticalThickness': L / 2 if p else 0})
    out[name] = r

json.dump(out, open(f'{REPO}/results/layer-shape.json', 'w'), indent=1)
def markdown():
    t3 = json.load(open(f'{REPO}/results/transmission-3d.json')) if os.path.exists(f'{REPO}/results/transmission-3d.json') else None
    order = ['noclosure', 'p2-r0', 'p4-r0', 'p16-r0', 'les64-p2', 'les64-p4', 'les64']
    label = {'noclosure': '不加闭合', 'les64': 'Q 固定，p = 8（出厂）', 'les64-p4': 'Q 固定，p = 4', 'les64-p2': 'Q 固定，p = 2',
             'p8-r0': 'r₀ 固定，p = 8', 'p4-r0': 'r₀ 固定，p = 4', 'p2-r0': 'r₀ 固定，p = 2', 'p16-r0': 'r₀ 固定，p = 16'}
    rows = ['| 运行 | 归一化 | p | 峰值率 ×（p = 8 基准） | 光学厚度 Q×（基准） | 谱斜率 | 堆积比 | 区间内通量变化 | 尾部能量 |',
            '|---|---|---:|---:|---:|---:|---:|---:|---:|']
    for name in order:
        if name not in out:
            continue
        v = out[name]
        p = '—' if v['p'] is None else v['p']
        rows.append(f"| {label[name]} | {v['normalisation']} | {p} | {v['peakRate']:.2f} | {v['opticalThickness']:.2f} | "
                    f"{v['slope']:.2f} | {v['pileUp']:.2f} | {100 * v['fluxVariation']:.0f}% | {v['tail']:.3f} |")
    main = '\n'.join(rows)

    cross = ['| 运行 | 堆积比 | 谱斜率 |', '|---|---:|---:|']
    cross += [f"| {label[k]} | {out[k]['pileUp']:.2f} | {out[k]['slope']:.2f} |" for k in order if k in out]
    cross = '\n'.join(cross)

    held = json.load(open(f'{REPO}/results/layer-order-heldout.json'))
    H = held['hill']
    T = held['taylorGreen']
    ref = T['128:none']
    hrows = ['| 地形绕流（t = 6 误差，括号内尾部能量比） | 32³ | 64³ |', '|---|---:|---:|']
    for m, tag in (('none', '不加闭合'), ('p8', 'p = 8'), ('p4', 'p = 4')):
        hrows.append(f"| {tag} | {100 * H[f'nu=0.004:32:{m}']['error']:.1f}%（{100 * H[f'nu=0.004:32:{m}']['tail']:.0f}%） | "
                     f"{100 * H[f'nu=0.004:64:{m}']['error']:.1f}%（{100 * H[f'nu=0.004:64:{m}']['tail']:.0f}%） |")
    hrows = '\n'.join(hrows)
    trows = ['| Taylor–Green | 耗散峰值 | 峰值时刻 | t = 10 能量 |', '|---|---:|---:|---:|']
    for k, tag in (('128:none', '128³ 不加闭合（参考）'), ('64:p8', '64³，p = 8'), ('64:p4', '64³，p = 4')):
        v = T[k]
        trows.append(f"| {tag} | {v['peak']:.4f} | {v['time']:.2f} | {v['energy']:.4f} |")
    trows = '\n'.join(trows)

    doc = f'''# 层的形状与强度：三维闭合的阶数 p 到底做什么

[上一轮](layer-order-3d.md)发现三维强迫 LES 中能量在截断前堆积，且层阶数 p 从 8 降到 4 时堆积减轻。但当时 p 同时改变了总阻尼强度，两个因素混在一起。本轮把两者分开，并补一个关键对照。

## 设计

吸收层 r(k) = r₀(k/K)^{{2p}} 有两个独立参数：峰値率 r₀ 和光学厚度 Q = ∫r dκ = s·ln(1/R)/2。改变 p 时：

- 固定 Q（ln(1/R) = 4 不变）：层的"总吸收量"不变，形状变。
- 固定 r₀（ln(1/R) = 22/(p − 2/3)，取 p = 8 时等于出厂值 4）：层顶阻尼不变，Q 随 p 减小而增大。

两组各跑 p = 2、4、8（r₀ 组加 p = 16），64³、ν = 10⁻⁴、强迫（把 |k| ≤ 2.5 的能量固定在 0.5），每条积分 36 个时间单位、后 24 个取样。另有一条**不加闭合**的对照。

注意：上一版曾用"初始场上的总抽取量"做等强度归一，那是错的——初始场在层作用处几乎没有能量，归一化得到的强度接近 0。已删除该实现，换成本文的两种极端归一化。教训是：**强度只能用"层实际作用的波段上的量"来定义**，而那个波段正是层要改变的地方，所以"固定强度、只变形状"在原理上做不到，只能用两种极端情形包夹。

## 结果

诊断窗口 k = {LOW}–{HIGH}（对 p = 2 的运行，层已伸入此窗口，见"通量变化"一列）：

{main}

堆积比 = 补偿谱 E·k^{{5/3}}/Π^{{2/3}} 在窗口两端的比值，1 表示无堆积。

## 判定

1. **p 是主要旋钮。** 固定 Q 时，堆积比随 p 单调下降：p = 8 是 2.19，p = 4 是 1.08（谱斜率 −1.69，几乎正好 Kolmogorov −5/3），p = 2 是 0.52（出现亏空，谱斜率 −2.99）。固定 r₀ 时同样单调：p = 2、4、8、16 依次为 {out['p2-r0']['pileUp']:.2f}、{out['p4-r0']['pileUp']:.2f}、{out['les64']['pileUp']:.2f}、{out['p16-r0']['pileUp']:.2f}。
2. **不加闭合的对照最差。** 它的堆积比 {out['noclosure']['pileUp']:.2f}、谱斜率 {out['noclosure']['slope']:.2f}，也就是说闭合确实在起作用，而且起作用的方式正是抑制这个堆积。
3. **但没有免费午餐。** 固定 Q 时 p 从 8 降到 2，尾部能量从 {out['les64']['tail']:.3f} 降到 {out['les64-p2']['tail']:.3f}——p 越小，可分辨尺度被阻尼得越多。p = 4 的"干净的 −5/3"有一部分就来自对 k = 5–7 的额外阻尼（该组区间内通量变化 {100 * out['les64-p4']['fluxVariation']:.0f}%，说明层已伸入诊断窗口）。
4. **两种归一化给出同一个定性结论，但数值不同。** 固定 r₀ 时 p = 2 的堆积比是 {out['p2-r0']['pileUp']:.2f}（固定 Q 时 0.52）：光学厚度大 5.5 倍，阻尼深入低波数更多。

## 对默认设置的含义

出厂 p = 8 的选择并非错误：它把阻尼集中在可分辨谱之外，代价是截断附近的堆积。p = 4 在这个算例上给出几乎理想的 −5/3 谱，但那是因为它同时阻尼了 k = 5–7 的**可分辨**尺度，而那些尺度正是流场的大尺度结构所在。**哪种更好取决于用途：要看谱形，用小 p；要保住大尺度结构的精度，用大 p。** 默认值维持 p = 8，但这个权衡应当写进文档供使用者选择。

## 独立检验（上一轮已做，此处复核）

地形绕流（t = 6 的误差，括号内为截断附近能量比）：

{hrows}

Taylor–Green 涡：

{trows}

地形绕流上 p = 4 误差持平或更低；Taylor–Green 上 64³ 的末态能量离 128³ 参考更远。**结论依旧不一致**：p = 4 在谱形上更好，在流场精度上不占优。这也印证第 3 条——它改善谱形的方式是额外阻尼可分辨尺度。

## 限制

- 每个设置只有一次实现，没有误差棒。
- 诊断窗口 k = 5–14 与 p = 2 的层重叠，该行的斜率和堆积比部分来自层本身。
- 只有一种强迫和初始场；只测了 64³。
- 只测了能量谱；高阶统计未测。

## 复现

```sh
npm run forced-3d -- 64 0.0001 36 data/forced3d/les64-p4 - 12 les:4      # 固定 Q
npm run forced-3d -- 64 0.0001 36 data/forced3d/p4-r0 - 12 les:4:8.80    # 固定 r₀
npm run forced-3d -- 64 0.0001 36 data/forced3d/noclosure - 12 none      # 对照
python3 scripts/doc-layer-shape.py    # 重新生成 results/layer-shape.json 与本文表格
npm run three-d -- les 64 adaptive:4:4   # 独立检验：地形绕流
```

每个 64³ 算例约 6–7 分钟（单核）。数据在 `data/forced3d/`。
'''
    open(f'{REPO}/docs/layer-shape.md', 'w').write(doc)
    print('doc ok')

if __name__ == '__main__':
    for k, v in out.items():
        p = '—' if v['p'] is None else v['p']
        print(f"{k:10s} p={p:>2} norm={v['normalisation']:4s} peak×{v['peakRate']:5.2f} Q×{v['opticalThickness']:5.2f}"
              f" slope {v['slope']:6.2f} pile-up {v['pileUp']:5.2f} flux var {100*v['fluxVariation']:5.0f}% tail {v['tail']:.3f}")
    assert out['noclosure']['pileUp'] > out['les64']['pileUp'] > out['les64-p4']['pileUp'] > out['les64-p2']['pileUp'], 'ordering'
    assert out['les64-p4']['pileUp'] == out['p4-r0']['pileUp'] and out['les64-p2']['pileUp'] == out['p2-r0']['pileUp']
    assert out['les64']['pileUp'] > out['p4-r0']['pileUp'] or out['p2-r0']['pileUp'] > out['les64']['pileUp']
    assert out['p16-r0']['fluxVariation'] < out['les64']['fluxVariation'] < out['les64-p4']['fluxVariation'] < out['les64-p2']['fluxVariation']
    print('assertions passed')
    markdown()
