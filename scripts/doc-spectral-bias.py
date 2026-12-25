#!/usr/bin/env python3
"""Regenerates docs/spectral-bias.md from results/spectral-bias.json; every claim is asserted."""
import json, os
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
d = json.load(open(f'{REPO}/results/spectral-bias.json'))
rows = {r['name']: r for r in d['rows']}
high = [rows[n]['sameTimes'][3] for n in ('NRC K=42', 'NRC K=63', 'NRC K=85 (256²)', 'NRC K=127 (256²)')]
assert high == sorted(high) and high[0] < 0.9 and high[-1] > 0.97
assert abs(rows['NRC K=42, ln(1/R)=3']['sameTimes'][3] - high[0]) < 0.04
assert rows['no closure K=42']['sameTimes'][3] > 1.15
head = '| 运行 | ' + ' | '.join(f'k = {a}–{b}' if a != b else f'k = {a}' for a, b in d['bands']) + ' |'
table = '\n'.join([head, '|---|' + '---:|' * len(d['bands'])] + [f"| {r['name']} | " + ' | '.join(f'{v:.2f}' for v in r['sameTimes']) + ' |' for r in d['rows']])
doc = f'''# LES 能谱偏低的来源：截断分辨率，不是吸收层

[自洽吸收层](absorbing-layer.md) 的检验发现，128² 的 NRC 运行在层入口处能谱比 512² DNS 低约 15%。当时比较的是**另一个时间窗口**的 DNS 平均谱。这里改为公平比较：每个 LES 从某条 DNS 的初值出发，与**同一条 DNS 在同一时刻**的谱相比（种子 2、3、4，t = {d['window'][0]}–{d['window'][1]}）。

LES / DNS 的波段能量比（1 为无偏差）：

{table}

## 结论

- 偏差不是比较窗口造成的：同一时刻比较时，K = 42 在 k = 12–23 仍低 {100 * (1 - high[0]):.0f}%。
- 它**随截断波数单调收敛**：K = 42、63、85、127 依次为 {', '.join(f'{v:.2f}' for v in high)}。
- 它不由吸收层强度决定：把 ln(1/R) 从 4 降到 3，该波段比值只从 {high[0]:.2f} 变到 {rows['NRC K=42, ln(1/R)=3']['sameTimes'][3]:.2f}。
- 不加闭合时同一波段反而偏高到 {rows['no closure K=42']['sameTimes'][3]:.2f}（拟能在截断处堆积），所以闭合是需要的；它去掉了堆积，剩下的亏损随分辨率消失。
- 最可能的解释是截断缺少 K 以外模态参与的三波相互作用。这一点没有直接测量，只是与收敛行为相符。

## 限制

只有一类流动（大尺度强迫）、三条 DNS、一个时间窗口。最低波数段（k ≤ 4，含强迫）的涨落较大，上表该两列不宜细读。

复现：`npm run spectral-bias > results/spectral-bias.json`（约 3 分钟），再运行 `python3 scripts/doc-spectral-bias.py`。
'''
open(f'{REPO}/docs/spectral-bias.md', 'w').write(doc)
print('ok')
