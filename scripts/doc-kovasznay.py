#!/usr/bin/env python3
"""Analyses the accumulated statistics of the resumable forced runs (data/forced3d) into
results/kovasznay-3d-128.json and prints the table used by docs/kovasznay-3d.md."""
import json, math, os
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

def analyse(s):
    n, K, nu, N = s['n'], s['K'], s['viscosity'], s['samples']
    E = [v / N for v in s['sumE']]
    Pi = [v / N for v in s['sumPi']]
    eps = s['sumDissipation'] / N
    lam = [None] * (K + 1)
    for k in range(2, K):
        if Pi[k] > 0 and E[k] > 0 and E[k + 1] > 0:
            # Pi(k) crosses k + 1/2, so the spectrum and the wavenumber are taken there as well
            lam[k] = Pi[k] / ((k + 0.5) ** 2.5 * (E[k] * E[k + 1]) ** 0.75)
    best = (0, 0)
    for a in range(3, K):
        for b in range(a, K):
            window = Pi[a:b + 1]
            if min(window) <= 0 or max(window) > 1.2 * min(window):
                break
            if b - a > best[1] - best[0]:
                best = (a, b)
    return {'n': n, 'K': K, 'viscosity': nu, 'samples': N, 'time': s['time'], 'dissipation': eps,
            'kEta': K * (nu ** 3 / eps) ** 0.25, 'E': E, 'Pi': Pi, 'lambda': lam,
            'plateau': list(best), 'piOverEpsilon': [p / eps for p in Pi]}

def difference(total, first):
    d = dict(total)
    for key in ('sumE', 'sumPi'):
        d[key] = [a - b for a, b in zip(total[key], first[key])]
    for key in ('samples', 'sumDissipation'):
        d[key] = total[key] - first[key]
    return d

def load(path):
    return json.load(open(f'{REPO}/data/forced3d/{path}'))

if __name__ == '__main__':
    runs = {'n64': analyse(load('n64/stats.json')), 'n128': analyse(load('n128/stats.json'))}
    if os.path.exists(f'{REPO}/data/forced3d/n128/stats-t31.json'):
        mid = load('n128/stats-t31.json')
        total = load('n128/stats.json')
        if total['samples'] > mid['samples'] >= 4:
            runs['n128-first'] = analyse(mid)
            runs['n128-second'] = analyse(difference(total, mid))
    json.dump(runs, open(f'{REPO}/results/kovasznay-3d-128.json', 'w'))
    for name, r in runs.items():
        print(f"{name:12s} samples {r['samples']:3d} t={r['time']} eps={r['dissipation']:.3f} kEta={r['kEta']:.2f} plateau(Pi within 20%) k={r['plateau']}")
    ks = [k for k in range(3, 20)]
    print('k      ' + ' '.join(f'{k:5d}' for k in ks))
    for name, r in runs.items():
        K = r['K']
        print(f'{name[:6]:6s} ' + ' '.join(f"{r['lambda'][k]:5.2f}" if k < K and r['lambda'][k] else '    -' for k in ks) + '  Lambda')
        print(f'{name[:6]:6s} ' + ' '.join(f"{r['piOverEpsilon'][k]:5.2f}" if k < K else '    -' for k in ks) + '  Pi/eps')

    a, b = runs['n64'], runs['n128']
    lam = [b['lambda'][k] for k in range(4, 10)]
    gap = max(abs(a['lambda'][k] / b['lambda'][k] - 1) for k in range(3, 14))
    halves = max(abs(runs['n128-first']['lambda'][k] / runs['n128-second']['lambda'][k] - 1) for k in range(3, 14))
    assert max(lam) < 0.35 and gap < 0.2 and halves < 0.12 and b['piOverEpsilon'][8] < 0.6 and b['plateau'][1] - b['plateau'][0] <= 2
    ks = [3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13]
    head = '| k | ' + ' | '.join(map(str, ks)) + ' |\n|---|' + '---:|' * len(ks)
    table = [head]
    for label, r in (('Λ，64³', a), ('Λ，128³', b)):
        table.append(f'| {label} | ' + ' | '.join(f"{r['lambda'][k]:.2f}" for k in ks) + ' |')
    for label, r in (('Π/ε，64³', a), ('Π/ε，128³', b)):
        table.append(f'| {label} | ' + ' | '.join(f"{r['piOverEpsilon'][k]:.2f}" for k in ks) + ' |')
    nl = '\n'
    doc = f'''# 128³ 强迫湍流中的 Λ：与 64³ 一致，但不是惯性区

回答[交接说明](HANDOFF.md)第 1 项。运行可续算（`scripts/forced-3d.ts`）：64³ 起转到 t = 20，状态无损载入 128³，积分到 t = {b['time']:.0f}，t > 22 起每 0.5 个时间单位取样（{b['samples']} 个）。ν = 0.006，K = 42，K·η = {b['kEta']:.2f}，ε = {b['dissipation']:.3f}。

## 结果

Λ(k) = Π(k) / (κ^(5/2) E^(3/2))，Π(k) 穿过的是 κ = k + ½，E 也取在那里（相邻两个壳层的几何平均）。

{nl.join(table)}

- **两种分辨率大体一致。** k = 3–13 内 64³ 与 128³ 的 Λ 相差最多 {100 * gap:.0f}%（两者的取样时段和样本数不同）。
- **统计上稳定。** 128³ 前后两段（{runs['n128-first']['samples']} 和 {runs['n128-second']['samples']} 个样本）相差不超过 {100 * halves:.0f}%。
- **k = 4–9 上 Λ = {min(lam):.2f}–{max(lam):.2f}**，低于 κ = 0.5。
- **这不是惯性区。** k = 8 处通量只剩 ε 的 {b['piOverEpsilon'][8]:.0%}，通量变化在 20% 以内的区间只有 k = {b['plateau'][0]}–{b['plateau'][1]}。64³ 与 128³ 的 Π/ε 曲线几乎重合，说明这是这个黏性下的物理耗散，**加网格不会产生平台**。
- k ≥ 14 处两种网格分开（64³ 接近其截断 K = 21），128³ 的 Λ 上升进入耗散区。

## 判定

交接说明设想的判据（存在通量平台时看 Λ 是否落在 0.4–0.6）**在 ν = 0.006 下无法适用**。要有平台必须降低黏性，而 128³ 在 ν = 0.006 时 K·η 已只有 {b['kEta']:.1f}，再降就分辨不了。所以需要 256³ 或更大的网格，这超出本机能力（每步约为 128³ 的 8 倍以上，步数约 2 倍）。速度定律在三维惯性区是否成立，**仍未判定**。

能确定的只有：在这个中等 Reynolds 数、受强迫影响的波段里，κ = 0.5 不成立。

## 附：对早先数值的更正

[早先的检验](kovasznay-3d.md)把 Π 取在 k + ½ 而 E 和波数取在 k，在谱比 k^(−5/3) 陡的地方会使 Λ 偏低。64³、ν = 0.012 的 k = 4–9 均值改正后从约 0.30 升到约 0.37。

## 限制

一种强迫（固定 |k| ≤ 2.5 的能量）、一次实现；样本间隔 0.5 个时间单位，彼此相关，没有给出误差棒；状态以单精度保存。

数据：`data/forced3d/n64`、`n128`（含可续算的状态），`results/kovasznay-3d-128.json`。续算：`npm run forced-3d -- 128 0.006 60 data/forced3d/n128 - 22`；生成本文：`python3 scripts/doc-kovasznay.py`。
'''
    open(f'{REPO}/docs/forced-3d-128.md', 'w').write(doc)
    print('doc ok')
