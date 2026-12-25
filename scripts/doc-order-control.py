#!/usr/bin/env python3
"""Generates docs/order-control.md from results/order-control-n{32,64}.json."""
import json, os
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

def load(n):
    path = f'{REPO}/results/order-control-n{n}.json'
    return json.load(open(path)) if os.path.exists(path) else None

d32 = load(32)
assert d32 and len(d32['results']) == 5
raw8 = next(r for r in d32['results'] if r['p'] == 8 and r['mode'] == 'raw')
c1, c2, c4, c8 = (next(r for r in d32['results'] if r['p'] == p and r['mode'] == 'fixedCutoff') for p in (1, 2, 4, 8))
assert raw8['mode'] == 'raw' and c8['mode'] == 'fixedCutoff'
assert abs(c8['r0'] - d32['targetR0']) < 1e-9
assert c1['spectrum'][5] < 1e-3 and c2['slope'] < -3 and c4['slope'] > -1 and c8['pileUp'] > 0.5

def row(r):
    return (f"| {r['p']} | {r['mode']} | {r['r0']:.1f} | {r['lambda']:.3f} | {r['slope']:.2f} | "
            f"{r['compensated'][0]:.2f} → {r['compensated'][1]:.2f} | {100*r['fluxVariation']:.0f}% | "
            f"{r['pileUp']:.2f} | {r['tailFraction']:.2f} |")

rows = '\n'.join(row(r) for r in d32['results'])
ratios = []
for p in (1, 2, 4, 8):
    ratios.append('| {} | {} | {} | {} |'.format(
        p, *(f'{x**(2*p):.3f}' for x in (0.5, 0.75, 0.9))))
ratios = '\n'.join(ratios)
d64 = load(64)
if d64:
    b64 = {r['p']: r for r in d64['results'] if r['mode'] == 'fixedCutoff'}
    assert b64[1]['spectrum'][5] < 1e-3 and b64[2]['slope'] < -2 and -1.2 < b64[4]['slope'] < -0.8 and b64[8]['pileUp'] > 0.3
section64 = ''
if d64:
    rows64 = '\n'.join(row(r) for r in d64['results'])
    section64 = f'''
## 64³ 重复

{rows64}

64³ 的区间是 k = 3–{d64['K'] // 2}，指标定义与 32³ 相同。
'''

doc = f'''# 把吸收层的形状与总抽取强度分开：一个对照实验

[三维能量堆积](layer-order-3d.md) 发现降低层阶数 p 能减轻截断前的能量堆积，但改 p 同时改变了闭合系数 r₀ ∝ (p − 1/3)/2。本文做一个更干净的对照：**固定截断处的阻尼率 r(K) = {d32['targetR0']:.1f}，只改变形状指数 p**（`FixedExtractionOrder3` 的同类对照 `ConstantCutoffOrder3`，见 `src/lib/turbulence/orderControl.ts` 与 `scripts/order-control.ts`）。

流动与 [三维能量堆积](layer-order-3d.md) 相同：32³、ν = 10⁻⁴、固定低波数能量的强迫，积分 40 个时间单位，对后 20 个取样。r(K) 取未修改 p = 8 闭合实测的时间平均最大值。

## 结果

补偿谱为 E(k)·k^(5/3)/Π(k)^(2/3)；`pileUp` 是 k ≥ 0.6K 与 k = 3–K/2 的能量比；`tail` 是 k ≥ 0.8K 占 k ≥ 3 能量的比例。

| p | 模式 | r(K) | 能量加权平均率 λ | 谱斜率（k=3–5） | 补偿谱 | 通量变化 | pileUp | tail |
|---:|---|---:|---:|---:|---|---:|---:|---:|
{rows}

固定 r(K) 后，形状指数 p 决定阻尼向低波数延伸多深，因为 r(k)/r(K) = (k/K)^(2p)：

| p | k/K = 0.50 | 0.75 | 0.90 |
|---:|---:|---:|---:|
{ratios}

## 判定

- **不存在“只改形状”的中立对照。** p 不是一个局部的顶端形状参数；它决定整个吸收层在谱上的宽度。固定顶端强度时，p = 1 把 k = 0.5K 处的阻尼提到 r(K) 的 25%，几乎抹掉可分辨段；p = 2 仍使谱过陡（斜率 {c2['slope']:.2f}）；p = 4 较平衡（{c4['slope']:.2f}）；p = 8 只作用在最顶端，留下堆积（pileUp = {c8['pileUp']:.2f}）。
- 未修改闭合里 r₀ 还随 p 改变：p = 1 的系数 (p − 1/3)/2 = 0.33，p = 8 为 3.83，相差约 11 倍。这个强度变化部分抵消了低 p 的宽层。因此[三维能量堆积](layer-order-3d.md)里“降低 p 更好”的观察是**形状与强度共同作用**的结果，不能解释成单纯的形状效应。
- 固定**总能量加权抽取**（另一种归一化，见提交历史中的 `FixedExtractionOrder3` 试验）会把阻尼集中到低波数高能量模态，顶端反而更弱，堆积更严重。归一化的选择本身就是物理假设。
- 因此默认 p = 8 没有被这个实验推翻；要找到更好的层，需要把剖面写成两个独立参数——顶端强度 r(K) 与宽度/曲率——并在固定通量或固定总耗散下做二维扫描，而不是继续扫单个 p。

## 限制

每个分辨率各一次实现、一种强迫。32³ 的斜率拟合区间只有 3 个壳层，64³ 为 k = 3–10，仍靠近强迫，不能当作惯性区斜率；补偿谱中的 Π 是同一运行的平均通量。两个分辨率在定性上一致。

## 复现

```sh
npm run order-control -- 32 40     # 约 3 分钟
npm run order-control -- 64 36     # 约 40 分钟（5 个变体顺序运行）
python3 scripts/doc-order-control.py
```

数据：`results/order-control-n32.json`{ '、`results/order-control-n64.json`' if d64 else '' }。
{section64}'''
open(f'{REPO}/docs/order-control.md', 'w').write(doc)
print('ok', len(doc))
