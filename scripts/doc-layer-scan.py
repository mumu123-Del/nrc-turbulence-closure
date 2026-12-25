#!/usr/bin/env python3
"""Generates docs/layer-scan.md from results/layer-scan-n32.json and the held-out runs."""
import glob, json, os, statistics as st
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
d = json.load(open(f'{REPO}/results/layer-scan-n32.json'))
rows = d['rows']
base = next(r for r in rows if r['label'] == 'baseline-p8')
grid = [r for r in rows if r['label'] != 'baseline-p8']
assert len(grid) == 27
diss = [r['closureDissipation'] for r in grid]
pile = [r['pileUp'] for r in grid]
spread = max(diss) / min(diss) - 1
pileRatio = max(pile) / min(pile)
assert spread < 0.5 and pileRatio > 50, (spread, pileRatio)
mono = all(
    all(a < b for a, b in zip(v, v[1:]))
    for rK in (8, 17, 34) for p in (1, 2, 4)
    for v in [[r['pileUp'] for r in sorted([x for x in grid if x['rK'] == rK and x['p'] == p], key=lambda x: x['start'])]]
)
assert mono
dec = sum(
    1 for start in (0.5, 0.65, 0.8) for p in (1, 2, 4)
    for v in [[r['pileUp'] for r in sorted([x for x in grid if x['start'] == start and x['p'] == p], key=lambda x: x['rK'])]]
    if v[-1] < v[0]
)
cands = [r for r in grid if r['pileUp'] < 0.35 and r['resolvedEnergy'] / base['resolvedEnergy'] >= 0.95
         and r['plateau'][1] - r['plateau'][0] + 1 >= 4]
assert len(cands) == 3
assert not [r for r in grid if r['slope'] <= -1.5 and r['plateau'][1] - r['plateau'][0] + 1 >= 4]

def scanrow(r):
    w = r['plateau'][1] - r['plateau'][0] + 1
    return (f"| {r['rK']} | {r['start']} | {r['p']} | {r['slope']:.2f} | {r['plateau'][0]}–{r['plateau'][1]} | {w} | "
            f"{r['pileUp']:.2f} | {r['resolvedEnergy'] / base['resolvedEnergy']:.2f} | {r['closureDissipation']:.3f} |")

table = '\n'.join(scanrow(r) for r in sorted(grid, key=lambda r: (r['rK'], r['start'], r['p'])))

# held-out results, if present
ho = {}
paths = glob.glob(f'{REPO}/results/layer-scan-heldout/ho-*.json') or glob.glob(f'{REPO}/.run/ho-*.json')
for path in paths:
    name = os.path.basename(path)[3:-5]
    try:
        lines = [json.loads(l) for l in open(path) if l.startswith('{')]
    except Exception:
        continue
    if lines:
        ho[name] = lines[0]
old = json.load(open(f'{REPO}/results/three-d.json'))
T = {(r['n'], r['closure']): r for r in old['taylorGreen']}
H = {(r['n'], r['closure']): r for r in old['terrain']}
HR = {(r['n'], r['closure']): r for r in old['terrainRough']}

def peak(r):
    s = r['series']; tot = [x['viscous'] + x['closure'] for x in s]
    i = max(range(len(tot)), key=tot.__getitem__)
    if i in (0, len(tot) - 1):
        return {'peak': tot[i], 'time': s[i]['time'], 'energy': s[-1]['energy']}
    a, b, c = tot[i - 1], tot[i], tot[i + 1]
    off = 0.5 * (a - c) / (a - 2 * b + c)
    return {'peak': b - 0.25 * (a - c) * off, 'time': s[i]['time'] + 0.25 * off, 'energy': s[-1]['energy']}

names = ['rK8-s0.65-p1', 'rK17-s0.65-p1', 'rK34-s0.5-p4']
sections = []
if any(f'{n}-tgv64' in ho for n in names):
    ref = peak(T[(128, 'none')])
    lines = ['| 闭合（64³ Taylor–Green） | 耗散峰值 | 峰值时刻 | t = 10 能量 |', '|---|---:|---:|---:|',
             f"| 128³ 参考（无闭合） | {ref['peak']:.4f} | {ref['time']:.2f} | {ref['energy']:.4f} |"]
    for label, r in (('p = 8（默认）', T[(64, 'adaptive')]),):
        v = peak(r); lines.append(f"| {label} | {v['peak']:.4f} | {v['time']:.2f} | {v['energy']:.4f} |")
    for n in names:
        key = f'{n}-tgv64'
        if key in ho:
            v = peak(ho[key]); lines.append(f"| {n} | {v['peak']:.4f} | {v['time']:.2f} | {v['energy']:.4f} |")
    sections.append('### Taylor–Green 涡（64³，Re = 1600）\n\n' + '\n'.join(lines))
for tag, store, nu in (('hill', H, '0.004'), ('rough', HR, '0.002')):
    present = [n for n in names if f'{n}-{tag}64' in ho or f'{n}-{tag}32' in ho]
    if not present:
        continue
    lines = [f'| 闭合（ν = {nu}） | 网格 | t = 6 误差 | 截断附近能量 |', '|---|---:|---:|---:|']
    for n_grid in (32, 64):
        for label, r in (('不加闭合', store[(n_grid, 'none')]), ('p = 8（默认）', store[(n_grid, 'adaptive')])):
            last = r['rows'][-1]
            lines.append(f"| {label} | {n_grid}³ | {100 * last['error']:.1f}% | {100 * last['tail']:.0f}% |")
        for n in present:
            key = f'{n}-{tag}{n_grid}'
            if key in ho:
                last = ho[key]['rows'][-1]
                lines.append(f"| {n} | {n_grid}³ | {100 * last['error']:.1f}% | {100 * last['tail']:.0f}% |")
    sections.append(f'### 地形绕流（ν = {nu}）\n\n' + '\n'.join(lines))
heldout = '\n\n'.join(sections) if sections else '（独立检验尚未完成。）'

# Where the damping acts: share of Σ r(k)E(k) below 0.85K, the diagnostic of docs/radial-mismatch.md.
Kscan = d['K']
def below_share(r):
    E = r['spectrum']
    if r['label'] == 'baseline-p8':
        f = lambda k: (k / Kscan) ** 16
    else:
        def f(k):
            t = (k / Kscan - r['start']) / (1 - r['start'])
            return r['rK'] * t ** r['p'] if t > 0 else 0.0
    num = den = 0.0
    for k in range(1, Kscan + 1):
        w = f(k) * E[k]
        den += w
        if k <= 0.85 * Kscan:
            num += w
    return num / den if den > 0 else float('nan')

baseShare = below_share(base)
candShares = {r['label']: below_share(r) for r in cands}
assert baseShare < 0.3 and all(v > 0.6 for v in candShares.values()), (baseShare, candShares)
shareTable = '\n'.join(['| 闭合 | 层下（k ≤ 0.85K）阻尼份额 |', '|---|---:|',
                        f"| p = 8（默认） | {baseShare:.2f} |"] +
                       [f"| {k} | {v:.2f} |" for k, v in candShares.items()])

# Verdict from the held-out terrain runs, if available.
verdict = ''
worst = []
for tag, store, nu in (('hill', H, '0.004'), ('rough', HR, '0.002')):
    for ng in (32, 64):
        ref = store[(ng, 'adaptive')]['rows'][-1]['error']
        for n in names:
            key = f'{n}-{tag}{ng}'
            if key in ho:
                err = ho[key]['rows'][-1]['error']
                worst.append((key, err, ref))
if worst:
    assert all(err > ref for _, err, ref in worst), worst
    lo = min(err / ref - 1 for _, err, ref in worst)
    hi = max(err / ref - 1 for _, err, ref in worst)
    tails = [ho[f'{n}-{tag}{ng}']['rows'][-1]['tail'] for tag in ('hill', 'rough') for ng in (32, 64)
             for n in names if f'{n}-{tag}{ng}' in ho]
    verdict = f"""
## 判定：筛选标准不能迁移

三个候选在**全部 {len(worst)} 个独立地形检验上都比默认 p = 8 更差**（误差高出 {100 * lo:.0f}%–{100 * hi:.0f}%），并把截断附近能量压到参考解的 {100 * min(tails):.0f}%–{100 * max(tails):.0f}%（默认为 61%–80%）。Taylor–Green 上能量也更远，只有 `rK17-s0.65-p1` 的峰值时刻（9.23）比默认（8.07）更接近参考 8.81。

**所以"低堆积 + 保住可分辨能量 + 宽通量平台"不是预报精度的有效代理。** 在强迫统计态上挑出的层，换到衰减/绕流算例就失效。默认 p = 8 没有被推翻。

### 与"阻尼放错位置"诊断的关系

[抽取过多与能量堆积](radial-mismatch.md) 测得真实次网格损失约一半发生在 k ≤ 0.85K，而默认闭合把九成放在顶端。本文的候选正是把阻尼下移：

{shareTable}

方向与该诊断一致（真值约 0.5），但**幅度过头**（0.66–0.82），而且预报反而更差。这说明只匹配阻尼的**径向分布**不够：先验测量同时指出默认闭合的**总量**是真实损失的 1.9–4.9 倍，两者必须一起匹配；在后验运行里流动还会自行调整谱形。把两件事分开调，会得到本文这样的失败。
"""


doc = f'''# 吸收层的三个独立旋钮：强度、层宽、曲率

[形状—强度对照](order-control.md) 的结论是：单参数族 (k/K)^2p 里 p 同时决定层宽和强度，无法分离。本文把层写成三个独立参数

```text
r(k) = rK · [ (k/K − start) / (1 − start) ]_+^p
```

`rK` 是截断处的阻尼率（强度），`start` 是层开始生效的波数比例（层宽 = 1 − start），`p` 是层内上升的曲率。代码 `src/lib/turbulence/layer2.ts`，扫描 `scripts/layer-scan.ts`。

流动与 [形状—强度对照](order-control.md) 相同：{d['n']}³（K = {d['K']}）、ν = 10⁻⁴、把 |k| ≤ 2.5 的能量钉在 0.5 的强迫，积分 {d['span']} 个时间单位，对后一半取样。共 27 个组合加一个未修改 p = 8 基线。

## 最重要的发现：总耗散不由闭合参数决定

27 个组合的**闭合耗散总量只在 {min(diss):.3f}–{max(diss):.3f} 之间变化（{100 * spread:.0f}%）**，而**堆积指标变化 {pileRatio:.0f} 倍**（{min(pile):.3f}–{max(pile):.2f}）。原因是这个强迫在稳态下要求"耗散 = 输入"，流动会自行调整谱形去满足它。

因此：**rK 不是"总抽取强度"的旋钮。** 三个参数真正决定的是耗散**发生在哪个波数**，而不是耗散多少。上一轮把 r(K) 当作强度旋钮的说法需要这样修正。

## 扫描结果

`pileUp` = k ≥ 0.6K 与 k = 3…K/2 的能量比；`可分辨能量` 相对基线；`平台` 是通量变化小于 20% 的最长连续壳层段。

| rK | start | p | 平台内斜率 | 平台 | 宽度 | pileUp | 可分辨能量 | 闭合耗散 |
|---:|---:|---:|---:|---|---:|---:|---:|---:|
{table}

基线（未修改 p = 8）：pileUp = {base['pileUp']:.2f}，平台 {base['plateau'][0]}–{base['plateau'][1]}，斜率 {base['slope']:.2f}，耗散 {base['closureDissipation']:.3f}。

## 规律

- **层宽 start 单调控制堆积**：在全部 9 个 (rK, p) 族里，start 从 0.5 增到 0.8 时 pileUp 严格上升。层越窄（越靠顶端），堆积越重。
- **强度 rK 的作用不一致**：固定 (start, p) 时，把 rK 从 8 提到 34 只在 {dec}/9 个族里降低堆积。它不是一个可靠的单调旋钮。
- **没有任何组合同时给出接近 −5/3 的斜率和宽平台**（斜率 ≤ −1.5 且平台宽度 ≥ 4 的组合为空）。这与 [128³ 强迫湍流](forced-3d-128.md) 一致：K = 10 时这个流动没有惯性区，**不能声称修好了惯性区谱**。

按"堆积 < 0.35、可分辨能量不低于基线 95%、平台宽度 ≥ 4"筛出三个候选：{', '.join(r['label'] for r in cands)}。

## 独立检验

这些算例没有参与上面的筛选。

{heldout}
{verdict}
## 限制

- 每个组合只有一次实现，只有一种强迫、一个分辨率（{d['n']}³）。
- 平台内的斜率靠近强迫段，不是惯性区读数。
- 总耗散受强迫约束这一结论只对"钉住低模态能量"的强迫成立；换成随机相位窄环强迫可能不同。

## 复现

```sh
npm run layer-scan -- 32 36 full      # 约 15 分钟，逐条落盘
python3 scripts/doc-layer-scan.py
```

数据：`results/layer-scan-n{d['n']}.json`；独立检验原始输出在 `results/layer-scan-heldout/`。
'''
open(f'{REPO}/docs/layer-scan.md', 'w').write(doc)
print('ok', len(doc), 'heldout sections', len(sections))
