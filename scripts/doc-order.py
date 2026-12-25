#!/usr/bin/env python3
"""Spectral slope and compensated spectrum of the forced LES runs versus the layer order p."""
import json, math, os
from importlib import import_module
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
base = import_module('doc-kovasznay')
REPO = base.REPO

def describe(path, lo, hi):
    r = base.analyse(base.load(f'{path}/stats.json'))
    E, Pi = r['E'], r['Pi']
    x = [math.log(k) for k in range(lo, hi + 1)]
    y = [math.log(E[k]) for k in range(lo, hi + 1)]
    mx, my = sum(x) / len(x), sum(y) / len(y)
    slope = sum((a - mx) * (b - my) for a, b in zip(x, y)) / sum((a - mx) ** 2 for a in x)
    # compensated with the flux, which is what is constant in the plateau
    comp = [E[k] * k ** (5 / 3) / Pi[k] ** (2 / 3) for k in (lo, hi)]
    flux = [Pi[k] for k in range(lo, hi + 1)]
    return {'n': r['n'], 'samples': r['samples'], 'range': [lo, hi], 'slope': slope, 'compensated': comp,
            'fluxVariation': max(flux) / min(flux) - 1, 'flux': sum(flux) / len(flux)}

if __name__ == '__main__':
    out = {}
    for n, rng, names in ((32, (3, 7), {1: 'les32-p1', 2: 'les32-p2', 4: 'les32-p4', 8: 'les32'}), (64, (3, 14), {2: 'les64-p2', 4: 'les64-p4', 8: 'les64'})):
        for p, path in names.items():
            if os.path.exists(f'{REPO}/data/forced3d/{path}/stats.json') and base.load(f'{path}/stats.json')['samples'] >= 8:
                out[f'{n}:{p}'] = describe(path, *rng)
    json.dump(out, open(f'{REPO}/results/layer-order-3d.json', 'w'), indent=1)
    for k, v in out.items():
        print(f"n:p={k:6s} samples {v['samples']:3d} slope {v['slope']:.2f}  compensated {v['compensated'][0]:.2f} -> {v['compensated'][1]:.2f}  flux var {100*v['fluxVariation']:.0f}%")

    held = json.load(open(f'{REPO}/results/layer-order-heldout.json'))
    a, b, c = out['64:2'], out['64:4'], out['64:8']
    assert c['compensated'][1] > b['compensated'][1] > a['compensated'][1] and c['slope'] > b['slope'] > a['slope']
    assert c['fluxVariation'] < 0.2 < b['fluxVariation'] < a['fluxVariation']
    H = held['hill']
    for nu in ('nu=0.004', 'nu=0.002'):
        for n in (32, 64):
            assert H[f'{nu}:{n}:p4']['error'] <= H[f'{nu}:{n}:p8']['error'] + 0.001 and H[f'{nu}:{n}:p4']['tail'] < H[f'{nu}:{n}:p8']['tail']
    T = held['taylorGreen']
    ref = T['128:none']
    assert abs(T['64:p4']['energy'] - ref['energy']) > abs(T['64:p8']['energy'] - ref['energy'])
    rows = ['| 网格 | p | 谱斜率 | 补偿谱（区间两端） | 区间内通量变化 |', '|---:|---:|---:|---:|---:|']
    rows += [f"| {k.split(':')[0]}³ | {k.split(':')[1]} | {v['slope']:.2f} | {v['compensated'][0]:.2f} → {v['compensated'][1]:.2f} | {100 * v['fluxVariation']:.0f}% |" for k, v in out.items()]
    tg = ['| Taylor–Green | 耗散峰值 | 峰值时刻 | t = 10 能量 |', '|---|---:|---:|---:|']
    tg += [f"| {k} | {v['peak']:.4f} | {v['time']:.2f} | {v['energy']:.4f} |" for k, v in T.items()]
    hl = ['| 地形绕流 | 网格 | 不加闭合 | p = 8 | p = 4 |', '|---|---:|---:|---:|---:|']
    for nu in ('nu=0.004', 'nu=0.002'):
        for n in (32, 64):
            cell = lambda m: f"{100 * H[f'{nu}:{n}:{m}']['error']:.1f}%（{100 * H[f'{nu}:{n}:{m}']['tail']:.0f}%）"
            hl.append(f"| ν = {nu[3:]} | {n}³ | {cell('none')} | {cell('p8')} | {cell('p4')} |")
    nl = '\n'
    doc = f'''# 三维强迫湍流中的能量堆积与吸收层阶数

三维闭合 `CascadeClosure3` 的吸收层 (k/K)^2p 沿用二维定下的 p = 8。本文用几乎无黏（ν = 10⁻⁴）的强迫 LES 检查它。这是对**模型**的检验，不是对 Navier–Stokes 方程的检验。

## 发现

能量通量在截断前有很宽的平台（p = 8 时变化不到 20%），这时惯性区应有 E ∝ k^(−5/3)，即补偿谱 E·k^(5/3)/Π^(2/3) 为常数。实测它向截断单调上升：64³、p = 8 时从 {c['compensated'][0]:.1f} 到 {c['compensated'][1]:.1f}，斜率 {c['slope']:.2f}。也就是能量在截断前**严重堆积**。

Frisch 等（2008, *Phys. Rev. Lett.* 101, 144501）指出高阶超黏性的行为趋近 Galerkin 截断，会产生部分热化的瓶颈。由此预言：降低 p，堆积减轻。结果与预言方向一致：

{nl.join(rows)}

区间在 32³ 上是 k = 3–7，在 64³ 上是 k = 3–14。通量变化超过 20% 的行说明吸收层已铺进该区间，其斜率和补偿谱**不能**当作惯性区读数（p = 1、2 都是如此）。p = 4 的通量变化也超过了 20%，所以它“更接近 −5/3”有一部分来自层本身的耗散，这个实验不能把两者完全分开。改变 p 同时也改变了总阻尼强度 r₀ ∝ (p − γ/2)，同样没有分离。

## 独立检验：p = 4 是否更好

这些算例没有参与上面的发现。地形绕流为 t = 6 的误差（括号内为截断附近能量与参考解之比）：

{nl.join(hl)}

{nl.join(tg)}

- 地形绕流：p = 4 的误差持平或更低，粗网格上改善 3–4 个百分点；但截断附近能量压得更低，离 100% 更远。
- Taylor–Green：没有改善，64³ 的末态能量离 128³ 参考反而更远。
- **结论不一致，因此默认值不改。**

## 与其它结果的关系和限制

- [三维次网格传输](subgrid-3d.md)的先验测量发现 NRC 取走的能量**过多**；本文的强迫 LES 却显示它挡不住堆积。两者一个是作用在真值场上的瞬时抽取，一个是模型自己演化出的统计态，尚未统一解释。
- 只有一种强迫（固定低波数能量）、每种设置一次实现，最大 64³。
- 平台区的 Λ 随 k 变化（见上），所以这些 LES **不能**用来测定 Kovasznay 常数。

数据：`results/layer-order-3d.json`、`results/layer-order-heldout.json`、`data/forced3d/les*`。复现：`npm run forced-3d -- 64 0.0001 36 data/forced3d/les64-p4 - 12 les:4`，然后 `python3 scripts/doc-order.py`；独立检验用 `npm run three-d -- les 64 adaptive:4:4`。
'''
    open(f'{REPO}/docs/layer-order-3d.md', 'w').write(doc)
    print('doc ok')
