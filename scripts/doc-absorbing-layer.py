#!/usr/bin/env python3
"""Writes docs/absorbing-layer.md from results/absorbing-layer.json; every number is checked."""
import json, math
import os
REPO=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
d=json.load(open(f'{REPO}/results/absorbing-layer.json'))
rows=d['rows']; dev=d['deviation']; pct=lambda v,n=1: f'{100*v:.{n}f}%'
sc, sd = d['speedClosure'], d['speedDns']
assert sc/sd > 1.25 and dev['linearWithClosureSpeed'] < dev['selfConsistentWithClosureSpeed']
assert dev['speedRenormalisation'] > 0.6 and dev['spectralDistortionLinear'] < dev['spectralDistortionTwoThirds']
assert d['designRatio'] < 0.6
last_ratio = d['rows'][-1]['attenuation'] / d['rows'][0]['attenuation'] / d['rows'][-1]['linear']
assert 1.6 < last_ratio < 2.6
budget = json.load(open(f'{REPO}/results/flux-budget.json'))
timestep = json.load(open(f'{REPO}/results/flux-budget-timestep.json'))
offsets = [sum(r) / len(r) - 1 for r in (x['ratio'] for x in timestep['runs'])]
assert offsets[0] > 0.08 and abs(offsets[-1]) < 0.015 and offsets == sorted(offsets, reverse=True)
pick=[r for r in rows if round(r['fraction'],2) in (0.55,0.69,0.76,0.83,0.90,0.95,0.98)]
first=rows[0]
t=['| k/K | Q(k)−Q(k₀) | 实测衰减 A | 线性律（用 s_闭合） | **自洽律（本文）** | 线性律（用 s_DNS） | 实测谱比 E/E₀ | 实测速度比 s/s₀ | A^{1/3} |',
   '|---:|---:|---:|---:|---:|---:|---:|---:|---:|']
for r in pick:
    dq=r['q']-first['q']; An=r['attenuation']/first['attenuation']
    t.append(f"| {r['fraction']:.2f} | {dq:.3f} | {An:.3f} | {r['linear']:.3f} | {r['selfConsistent']:.3f} | {math.exp(-2*dq/sd):.3f} | {r['energyRatio']/first['energyRatio']:.3f} | {r['speed']/rows[0]['speed']:.3f} | {An**(1/3):.3f} |")
table='\n'.join(t)
peak=max(r['speed']/rows[0]['speed'] for r in rows)
doc=f'''# 自洽吸收层：一个自建理论的推导与它被自己的数据否证

这份文档记录一个我自己推导的闭合理论，以及用已有数据对它做的判定。**结论是它被否证了。** 保留全文，因为它同时给出了两个此前不知道的定量事实，并且修正了 [二维检验](turbulence.md) 里一处关于设计反射率的表述。

它不涉及 Navier–Stokes 方程的正则性，也没有解决任何维度上的湍流问题。

## 出发点：吸收层的设计强度是猜的

[NRC](turbulence.md) 在截断前设一层阻尼 r(k) = r₀(k/K)^{{2p}}，强度由

```text
r₀ = p·s·ln(1/R)
```

决定。这个公式来自一个**线性**输运模型：假定级流速度 s 在层内不变，于是透过率 A = exp(−2Q/s)，Q = ∫r dκ，κ = ln k。R = e⁻⁴ ≈ 1.8% 是设计值，p = 8。

问题是：s 在层内真的不变吗？阻尼会削掉小尺度能量，而 Kovasznay 闭合说速度由当地谱决定，谱变了速度就该变。**如果 s 随衰减下降，层就比设计的更能吸收；r₀ 应当相应减小。** 这就是本文要推导并检验的东西。

## 推导

设 I(k) 是级串着的不变量在单位 κ 内的含量（二维为拟能 k³E，三维为能量 kE），Π = sI 是穿过 k 的通量。层内稳态、只有阻尼：

```text
dΠ/dκ = −2 r I                                    (1)
```

Kovasznay 闭合把速度与当地含量联系起来。二维拟能级串 E = C′η^{{2/3}}k⁻³ 给出 I = k³E = C′η^{{2/3}}，于是

```text
s = η/I = C′^(−3/2) √I                            (2)
```

（三维能量级串同样给出 s = C^(−3/2)√(k³E)，形式一致，见 [尺度空间传输](scale-space-transmission.md)。）

记 A = Π/Π₀，Π₀ 为层入口处的通量。由 (1)(2)：

```text
I = Π/s = Π₀A/s,   又 I = (s/κ_c)²   ⇒   s³ = Π₀κ_c²A   ⇒   s = s₀ A^(1/3)      (3)
dA/dκ = −(2r/s)A = −(2r/s₀) A^(2/3)                                            (4)
```

(4) 令 u = A^{{1/3}} 即线性：du/dκ = −2r/(3s₀)，积分得**闭式衰减律**

```text
A(k) = [1 − 2Q(k)/(3s₀)]³,      Q(k) = ∫_{{κ₀}}^κ r dκ                        (5)
```

以及配套的设计规则：要 A(K) = R，需 Q(K) = (3s₀/2)(1 − R^{{1/3}})，对 r = r₀(k/K)^{{2p}} 即

```text
r₀ = 3p·s₀·(1 − R^(1/3))                                                       (6)
```

**与线性律的比较。** 线性律给 r₀ = p s₀ ln(1/R)；两者之比是 3(1−R^{{1/3}})/ln(1/R) = {d['designRatio']:.3f}（R = e⁻⁴）。也就是说，自洽理论要求把层**减弱 45%**——因为速度在层内下降，同样的 r 会吸收更多。

(5) 还预言两件事，都不依赖层的形状，因此可以独立检验：

```text
s(k)/s₀ = A^(1/3)          速度在层内下降
E(k)/E₀ = A^(2/3)          谱的畸变（因为 I = k³E，且 Π = sI）
```

在 (4) 中 A 会在有限的 Q = 3s₀/2 处降到零：自洽层有**有限厚度**就能完全吸收，而线性律只有指数尾巴。这是两个理论最尖锐的区别。

## 检验

二维强迫湍流，128² 网格、K = 42、ν = 10⁻⁴、μ = 0.1，与[基准检验](turbulence.md)同一算例。三条 DNS（种子 2、3、4）各积分 24 个时间单位，对后 16 个取平均（共 {d['samples']} 个样本）。参考谱与参考通量取自已入库的 512² DNS 时间平均（`results/afsc.json`）。

**一个必须先扣掉的偏置。** LES 的谱在层入口（k = 0.55K）处已经比 DNS 低 {pct(1-d['biasAtLayerStart']['energy'])}（能量比 {d['biasAtLayerStart']['energy']:.3f}，通量比 {d['biasAtLayerStart']['flux']:.3f}）。本文的理论不描述这个偏置，所以所有预言都在层入口归一化，只检验层内衰减的**形状**。

**用哪个 s。** 闭合自己测到的窗口速度是 {sc:.3f}，而 DNS 在同一窗口的速度是 {sd:.3f}，比它低 {pct(1-sd/sc)}——因为 LES 谱偏低而通量相近，s = Π/I 就偏大。两者都试。

{table}

相对均方根偏差（越接近 0 越好）：

| 预言 | 偏差 |
|---|---:|
| 线性律 A = exp(−2Q/s)，s 取闭合测值 | **{dev['linearWithClosureSpeed']:.3f}** |
| 线性律，s 取 DNS 值 | {dev['linearWithDnsSpeed']:.3f} |
| **自洽律 (5)** | {dev['selfConsistentWithClosureSpeed']:.3f} |
| 速度自洽 s/s₀ = A^{{1/3}} | {dev['speedRenormalisation']:.3f} |
| 谱畸变 E/E₀ = A^{{2/3}} | {dev['spectralDistortionTwoThirds']:.3f} |
| 谱畸变 E/E₀ = A | {dev['spectralDistortionLinear']:.3f} |

## 判定：三个预言都不成立

1. **自洽律比线性律更差**（{dev['selfConsistentWithClosureSpeed']:.3f} 对 {dev['linearWithClosureSpeed']:.3f}）。它吸收得太狠：在 k = 0.95K 处预言 {pick[-2]['selfConsistent']:.3f}，实测 {pick[-2]['attenuation']/first['attenuation']:.3f}；在 0.98K 处预言 {pick[-1]['selfConsistent']:.3f}，实测 {pick[-1]['attenuation']/first['attenuation']:.3f}。"有限厚度完全吸收"这一最尖锐的预言，方向就是错的。
2. **速度不自洽。** 实测 s 在层内**上升**到入口的 {peak:.2f} 倍，而 (3) 要求它降到 A^{{1/3}}（末端 {pick[-1]['attenuation']/first['attenuation']:.0%} 对应 {(pick[-1]['attenuation']/first['attenuation'])**(1/3):.2f}）。偏差 {dev['speedRenormalisation']:.3f}，是所有检验里最大的。Kovasznay 关系在层内不成立——很可能是因为层内谱已远离局地平衡，而 (2) 正是局地平衡的产物。
3. **谱畸变是 A，不是 A^{{2/3}}**（{dev['spectralDistortionLinear']:.3f} 对 {dev['spectralDistortionTwoThirds']:.3f}）。这与第 2 条自洽：若 s 不重整化，则 I = Π/s 正比于 A，E = I/k³ 也正比于 A。

设计规则 (6) 因此不能采用：它把层减弱 {pct(1-d['designRatio'])}，而实测已经**吸收不足**。

## 顺带得到的两个定量事实

- **同一波数上，实测通量是线性预言的 {last_ratio:.1f} 倍。** 在 k = {d['rows'][-1]['fraction']:.2f}K 处实测（归一后）{d['rows'][-1]['attenuation']/d['rows'][0]['attenuation']:.3f}，线性律预言 {d['rows'][-1]['linear']:.3f}。**更正：本文早先版本写的“实际透过率是设计值的约 8 倍”是错的**，它把 k = 0.98K 处的实测值和 k = K 处的设计值 R = {math.exp(-4):.3f} 相比，两者不在同一位置。而且由下面的收支恒等式，k = K 处的通量在任何闭合下都恒为零，R 本身无法这样测量。
- **闭合系统性高估级流速度。** 它测到 {sc:.3f}，DNS 是 {sd:.3f}，偏高 {pct(sc/sd-1)}。原因是 LES 的 I = k³E 在窗口内偏低而通量相近。这使实际阻尼比"用 DNS 速度设计的层"强约三分之一。

这两条都指向“层比设计的更强或更弱”取决于怎么量：速度被高估使阻尼偏强，而层内通量又高于线性预言。[turbulence.md](turbulence.md) 的敏感性扫描里，改变 ln(1/R) 并不带来一致的改善。

## 这说明了什么

- 线性输运模型虽然也只是近似（偏差 {dev['linearWithClosureSpeed']:.0%}），但它是三者中最好的，且形式最简单。**没有理由换成自洽版本。**
- 把 Kovasznay 闭合代入吸收层，得到的自洽解在数学上干净，在物理上错。错在它假设层内仍是局地平衡的级串；而层的作用恰恰是破坏局地平衡。
- 一个可检验的理论被自己的数据否证，这比一个不可检验的"新框架"有用。本文的全部数字可由 `npm run layer` 复现。

## 更正：“速度剖面解释了偏差符号”是循环论证

本文早先版本用层内实测速度 s(k) = Π/I（二维上升、三维下降）“解释”了两个维度里吸收偏差的符号相反。**这不是解释。** 统计稳态下 LES 有精确的收支恒等式

```text
Π(k) = Σ_{{|k'| > k}} 2 (r + ν|k'|² + μ) |ω̂|²
```

即通量由它上方被阻尼掉多少决定。于是 dlnΠ/dκ = −2 r_eff I/Π = −2 r_eff/s 按 s = Π/I 的定义**恒成立**：用实测 s 代入衰减公式，必然重现实测衰减，符号当然也对得上。它没有预言能力。

数值核对（`npm run flux-budget`，二维，同一闭合）：通量与上方耗散之比随时间步缩小趋于 1。

{{budget_table}}

默认步长下约 {{offset0}}% 的偏差是时间分裂误差（阻尼在每步末尾施加，层内 r·Δt 不小），不是恒等式不成立。预报误差对步长不敏感（此前在 CFL 0.7–2.5 上逐位几乎相同），但凡是用瞬时场做收支分析，都要记得这一项。

因此仍然有效的只是“速度剖面是什么样”这个测量，以及对 Kovasznay 关系 Π ∝ I^(3/2) 的否证（那是关于 Π 与 I 的独立陈述）。**两个维度偏差符号相反的原因仍然未知。** 另外，三维的测量取自衰减中的 Taylor–Green 涡，收支里还有时间导数项；二维的参考通量来自无截断的 DNS，而 LES 在截断附近缺少部分三波相互作用——衰减比 A 把这个截断效应和吸收层混在了一起，这是本文检验设计本身的缺陷。

## 设计反射率 R 是杠杆吗

上面发现层内通量高于线性预言。一个自然的想法是加大 ln(1/R) 来压低它。`sensitivity` 命令把 ln(1/R) 从 2 扫到 12（每类流动一条 DNS，128² 网格，两个截断），结果是**加大反而更差**：

{{atten_table}}

- 两类流动的极小值都在 ln(1/R) = 3–6 之间，与出厂值 4 相差不超过 1%。R 在一个较宽的范围内都无所谓。
- 把 ln(1/R) 推到 12会让误差恶化 {{worst12}}%。
- 同一扫描里 p 的偏好方向相反（大尺度强迫偏好 p = 12，小尺度强迫偏好 p = 6），幅度都在 6% 以内，所以 p = 8 保持不变。

**结论：R 不是精度目标，而是稳定性与鲁棒性参数。** “只有 1.8% 的拟能到达截断”只是线性输运模型里的名义说法，无法直接测量；加大它并不让预报更准。[turbulence.md](turbulence.md) 的参数表已据此加注。

数据：`results/sensitivity-attenuation.json`。

## 限制

- 只在**二维、一个流动、一种层形状**（p = 8）上检验。敏感性扫描每类流动只用一条 DNS，比正文的三条更少。三维的吸收层是否也偏离自洽律，未测；上一轮的三维传输检验（[尺度空间传输](scale-space-transmission.md)）方向相反（实测比线性预言吸收更快），两者并不一致，需要解释。
- LES 与 DNS 的全局谱偏置（约 15%）被归一化扣掉了，但它本身是一个未被解释的系统误差。
- 时间平均只有 16 个时间单位，通量在小 k 处的统计涨落可见（实测 A 在层入口附近达到 1.07）。

## 复现

```sh
npm run layer                 # 约 20 秒，输出 results/absorbing-layer.json
npm run layer -- 2            # 只用一条 DNS
```

代码：[检验脚本](../scripts/absorbing-layer.ts) · [闭合](../src/lib/turbulence/closures.ts)
'''
t3=json.load(open(f'{REPO}/results/transmission-3d.json'))
prof=t3['speedProfile']; base3=prof[0]['ratio']
rows3={round(r['fraction'],2):r for r in t3['rows']}
prof2=[(r['fraction'], r['speed']/rows[0]['speed']) for r in rows]
speed2d_peak=max(v for _,v in prof2); speed2d_end=prof2[-1][1]
speed2d_arg=max(prof2,key=lambda x:x[1])[0]
speed3d_90=next(r['ratio']/base3 for r in prof if abs(r['fraction']-0.90)<0.02)
assert speed2d_peak>1.5 and speed3d_90<0.8, (speed2d_peak, speed3d_90)
last2=rows[-1]; a2d=last2['attenuation']/first['attenuation']; p2d=last2['linear']
r3=rows3[0.9]; a3d=r3['measured']; p3d=r3['predicted']
assert a2d>p2d and a3d<p3d, (a2d,p2d,a3d,p3d)
picks2=[0.55,0.69,0.83,0.90,0.98]; picks3=[0.62,0.71,0.81,0.90,1.0]
cells=[next((f'{v:.2f}' for x,v in prof2 if abs(x-f_)<0.011),'—') for f_ in picks2]
cells3=[next((f'{r["ratio"]/base3:.2f}' for r in prof if abs(r['fraction']-f_)<0.011),'—') for f_ in picks3]
speed_table=('| 层内位置 k/K | '+' | '.join(f'{x:.2f}' for x in picks2)+' |\n|---|'+'---:|'*len(picks2)+'\n'
  '| 二维 s/s(入口) | '+' | '.join(cells)+' |\n| 三维 s/s(入口) | '+' | '.join(cells3)+' |\n\n'
  '（二维取 128² 强迫湍流的时间平均，见上一节；三维取 64³ Taylor–Green 涡 t = 6–12 的平均，`npm run transmission -- 3d 64`。两边都用各自级串不变量的 Π/I 定义速度，并归一到层入口。）')
sen=json.load(open(f'{REPO}/results/sensitivity-attenuation.json'))['runs']
keys=[k for k in ('forced:42','forced:63','small:42','small:63') if k in sen]
assert len(keys)==4
names={'forced:42':'大尺度强迫 K = 42','forced:63':'大尺度强迫 K = 63','small:42':'小尺度强迫 K = 42','small:63':'小尺度强迫 K = 63'}
levels=['2','3','6','8','12']
rows=['| ln(1/R) | '+' | '.join(names[k] for k in keys)+' |','|---:|'+'---:|'*len(keys)]
for L in levels:
    cells=[]
    for k in keys:
        v=sen[k]['variants'][f'ln(1/R) = {L}']; cells.append(f'{v:+.1f}%')
    rows.append(f'| {L} | '+' | '.join(cells)+' |')
atten_table='\n'.join(rows).replace('| -','| −')
worst12=max(sen[k]['variants']['ln(1/R) = 12'] for k in keys)
assert worst12>5 and all(min(sen[k]['variants'][f'ln(1/R) = {L}'] for L in ('3','6'))<=1.0 for k in keys)
rows_b=['| CFL | Δt | 通量 / 上方耗散（k = 23、29、35、38 的平均） |','|---:|---:|---:|']
rows_b+=[f"| {x['cfl']} | {x['dt']:.5f} | {sum(x['ratio'])/len(x['ratio']):.3f} |" for x in timestep['runs']]
doc=doc.replace('{budget_table}','\n'.join(rows_b)).replace('{offset0}',f'{100*offsets[0]:.0f}')
doc=doc.replace('{speed_table}',speed_table).replace('{speed2d_peak:.2f}',f'{speed2d_peak:.2f}').replace('{speed2d_end:.2f}',f'{speed2d_end:.2f}').replace('{speed2d_arg:.2f}',f'{speed2d_arg:.2f}').replace('{speed3d_90:.2f}',f'{speed3d_90:.2f}').replace('{a2d:.3f}',f'{a2d:.3f}').replace('{p2d:.3f}',f'{p2d:.3f}').replace('{a3d:.3f}',f'{a3d:.3f}').replace('{p3d:.3f}',f'{p3d:.3f}').replace('{atten_table}',atten_table).replace('{worst12}',f'{worst12:.1f}')
rf=json.load(open(f'{REPO}/results/resolved-flux.json'))
fr={r['k']:r for r in rf['rows']}
assert all(fr[k]['ratio']>0.93 for k in (18,23,29,32)) and fr[38]['ratio']<0.7 and fr[41]['ratio']<0.35
assert all(v<0.95 for k in (38,40,41) for v in fr[k]['seeds'])
ft=['| k | k/K | LES 通量 | 滤波 DNS 通量（同样截断在 K） | 比值 | 三个种子 |','|---:|---:|---:|---:|---:|---|']
ft+=[f"| {r['k']} | {r['k']/rf['K']:.2f} | {r['les']:.2f} | {r['filteredDns']:.2f} | {r['ratio']:.2f} | {', '.join(f'{v:.2f}' for v in r['seeds'])} |" for r in rf['rows']]
section="""## 用正确的参照重测：层在顶端阻尼过强

上面的检验把 LES 通量与**全分辨率** DNS 通量相比，混入了截断本身的效应。LES 能表示的只有 |k| ≤ K 内部的三波相互作用，所以公平的参照是：把同一时刻的 DNS 场截断到 K，再算它携带的通量。同样的种子、同样的时刻（`npm run resolved-flux`）：

"""+'\n'.join(ft)+"""

- 在 0.43K–0.76K，两者相差不超过 7%。
- 偏差集中在顶端：0.90K 处 LES 只有参照的 """+f"{fr[38]['ratio']:.0%}"+"""，0.98K 处只有 """+f"{fr[41]['ratio']:.0%}"+"""，三个种子一致。
- 因此相对真值，**吸收层在顶端阻尼过强**。本文前面“实测通量高于线性预言”只说明线性输运模型高估了衰减，**不**说明层吸收不足。
- 这是先验意义上的比较：它不说明减弱阻尼会改善预报。敏感性扫描里 ln(1/R) = 3 与 4 的预报误差相差约 1%。
- k ≤ 12 处比值 0.88–0.90，种子间差异大（0.82–1.01），这里不解读。

"""
assert '## 限制' in doc
doc=doc.replace('## 限制',section+'## 限制',1)
open(f'{REPO}/docs/absorbing-layer.md','w').write(doc)
print('doc chars',len(doc))
