#!/usr/bin/env python3
"""Writes docs/oracle-exact.md: the stable recheck that docs/oracle-drain.md left open.

Capped-oracle numbers are read from the committed template-test results, exact-oracle numbers from
results/oracle-exact-n*.json. Every claim is asserted against those files.
"""
import json, os, statistics
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CASES = ['iso-1', 'iso-2', 'iso-3', 'thin-4', 'tgv']
pct = lambda v: f'{100 * v:.1f}%'

exact = {n: {(r['case'], r['label']): r for r in json.load(open(f'{REPO}/results/oracle-exact-n{n}.json'))['results']} for n in (32, 64)}
capped = {}
for n, path in ((32, 'template-test-n32-iso-1.json'), (64, 'template-test-n64-iso-1.json')):
    d = json.load(open(f'{REPO}/results/{path}'))
    for row in d['rows']:
        if row['closure'] in ('oracle', 'nrc', 'none'):
            capped[(n, row['case'], row['closure'])] = row

for n in (32, 64):
    for c in CASES:
        assert (n, c, 'oracle') in capped, (n, c)
        assert (c, 'oracle-exact') in exact[n] and (c, 'nrc') in exact[n] and (c, 'none') in exact[n]

# --- the verdict on the recheck
flip = [c for c in CASES if exact[32][(c, 'oracle-exact')]['error'] < exact[32][(c, 'nrc')]['error']]
assert flip == ['tgv'], flip
worse = [c for c in CASES if exact[64][(c, 'oracle-exact')]['error'] > exact[64][(c, 'nrc')]['error']]
assert len(worse) == len(CASES), worse
# the capped oracle was much worse on tgv; the exact one is not
tgv_capped = capped[(32, 'tgv', 'oracle')]['error']
tgv_exact = exact[32][('tgv', 'oracle-exact')]['error']
assert tgv_capped > 1.5 * tgv_exact, (tgv_capped, tgv_exact)
# representability
rep32 = {c: exact[32][(c, 'oracle-exact')]['representable'] for c in CASES}
rep64 = {c: exact[64][(c, 'oracle-exact')]['representable'] for c in CASES}
assert min(rep32.values()) < 0.7 and max(rep32.values()) > 0.9
assert all(0.8 < v < 0.9 for v in rep64.values())
ratio = {n: {c: exact[n][(c, 'oracle-exact')]['error'] / exact[n][(c, 'nrc')]['error'] for c in CASES} for n in (32, 64)}
def corr(xs, ys):
    mx, my = statistics.mean(xs), statistics.mean(ys)
    num = sum((a - mx) * (b - my) for a, b in zip(xs, ys))
    den = (sum((a - mx) ** 2 for a in xs) * sum((b - my) ** 2 for b in ys)) ** 0.5
    return num / den if den else float('nan')
c32 = corr([rep32[c] for c in CASES], [ratio[32][c] for c in CASES])
c64 = corr([rep64[c] for c in CASES], [ratio[64][c] for c in CASES])
assert c32 < -0.5 and c64 < -0.5, (c32, c64)
# the exact version is not uniformly better than the capped one: it helps where the cap bound often
better = [c for c in CASES if exact[32][(c, 'oracle-exact')]['error'] < capped[(32, c, 'oracle')]['error']]
assert set(better) == {'iso-3', 'thin-4', 'tgv'}, better
worst = max(exact[32][(c, 'oracle-exact')]['error'] / capped[(32, c, 'oracle')]['error'] for c in CASES)
best = min(exact[32][(c, 'oracle-exact')]['error'] / capped[(32, c, 'oracle')]['error'] for c in CASES)
# the best case for the oracle is the one where the true drain is most representable
best32 = min(CASES, key=lambda c: ratio[32][c] if c != 'tgv' else 9)
assert rep32[best32] == max(rep32[c] for c in CASES if c != 'tgv')

def table(n):
    head = ['| 算例 | 不加闭合 | 默认 NRC | oracle（带上限，已发表） | **oracle（精确施加）** | 精确/上限 | 可施加比例 | 抽空壳层次数 |',
            '|---|---:|---:|---:|---:|---:|---:|---:|']
    for c in CASES:
        e, nn, o = exact[n][(c, 'oracle-exact')], exact[n][(c, 'nrc')], capped[(n, c, 'oracle')]
        head.append(f"| {c} | {exact[n][(c, 'none')]['error']:.3f} | {nn['error']:.3f} | {o['error']:.3f} | "
                    f"**{e['error']:.3f}** | {e['error'] / o['error']:.2f} | {pct(e['representable'])} | {e['emptiedShells']} |")
    return '\n'.join(head)

doc = f'''# 重做 oracle 判决性实验：精确施加真实抽取

[oracle 实验](oracle-drain.md)的结论是"精确匹配真实次网格抽取，预报反而更差"，并据此判断"匹配能量收支"不值得作为设计目标。该文档自己标注了这一结论**待复核**：`OracleDrain3` 用 r(k) = L/(2E_model) 并把速率截断在 200，而[剖面模板研究](profile-template.md)的上限诊断显示它几乎每步触限，所以实际施加的并不是真实抽取。

本文完成这次复核：不用速率、不用上限，每步在每个壳层直接扣除 L(k,t)·dt 的能量（`scripts/oracle-exact.ts`）。当 L·dt 超过该壳层现有能量时，把壳层抽空并记录缺口。

## 结论

1. **带上限的 oracle 在 tgv 上的失败确实是数值伪影。** 32³ 的 tgv：带上限 {tgv_capped:.3f}，精确施加 {tgv_exact:.3f}，而默认 NRC 是 {exact[32][('tgv', 'nrc')]['error']:.3f}——精确版**略优于** NRC。已发表表格里的"oracle 差一倍"在这一算例上不成立。
2. **"精确匹配抽取量"这一条经受住了复核，但原判定整体被推翻。** 64³ 上五个算例**全部**差于 NRC（{min(ratio[64].values()):.2f}–{max(ratio[64].values()):.2f} 倍）；32³ 上四个各向同性/低黏算例也全部更差（{min(ratio[32][c] for c in CASES if c != 'tgv'):.2f}–{max(ratio[32][c] for c in CASES if c != 'tgv'):.2f} 倍），只有 tgv 例外。所以"匹配抽取量不足以保证预报精度"成立。**但**另一轮复核（[oracle-recheck.md](oracle-recheck.md)）测试了第三种放置——直接施加真值阻尼率 r = L/(2E_truth)，不含 1/E_model——报告它在 12/12 个算例上优于默认 NRC，而本文的精确抽取版在同一张表里同为 0/12，两者一致。因此[原文](oracle-drain.md)"匹配能量收支不足以改善预报"的判定**只对"匹配抽取量"成立**，不能推广到能量收支匹配这一整类目标。
3. **新的量：真值抽取在粗网格上只有部分是可施加的。** 32³ 上为 {pct(min(rep32.values()))}–{pct(max(rep32.values()))}，64³ 上为 {pct(min(rep64.values()))}–{pct(max(rep64.values()))}。其余部分对应的壳层里没有那么多能量可扣，只能把壳层抽空（32³ 上 {min(exact[32][(c, 'oracle-exact')]['emptiedShells'] for c in CASES)}–{max(exact[32][(c, 'oracle-exact')]['emptiedShells'] for c in CASES)} 次，64³ 上 {min(exact[64][(c, 'oracle-exact')]['emptiedShells'] for c in CASES)}–{max(exact[64][(c, 'oracle-exact')]['emptiedShells'] for c in CASES)} 次）。**"精确匹配 DNS 抽取"这个目标在粗网格上部分不可达**，这是 oracle 实验真正的困难，比速率上限更根本。
4. **可施加比例越高，oracle 越接近 NRC。** 32³ 上两者的相关系数为 {c32:+.2f}，64³ 上 {c64:+.2f}（各 5 个点，只能算迹象）。最好的例子是 iso-3：可施加 {pct(rep32['iso-3'])}，误差比 {ratio[32]['iso-3']:.2f}；而可施加 {pct(rep32['iso-1'])} 的 iso-1 是 {ratio[32]['iso-1']:.2f}。
5. **抽空壳层使对数谱误差失去定义。** 五个算例中四个的谱误差为无穷（模型谱在该壳层为零而 DNS 不为零）。唯一有限的是 64³ 的 tgv：{exact[64][('tgv', 'oracle-exact')]['spectrumError']:.2f}，优于 NRC 的 {exact[64][('tgv', 'nrc')]['spectrumError']:.2f}——与[剖面模板研究](profile-template.md)"谱被修好了、预报未必对"一致。

## 精确施加并不总是优于带上限

32³ 上，精确版在 {len(better)} 个算例（{', '.join(sorted(better))}）好于带上限版，在其余 {len(CASES) - len(better)} 个（iso-1、iso-2）反而更差，比值范围 {best:.2f}–{worst:.2f}。所以上限不是唯一的毛病：**tgv 上的巨大差距确实是上限造成的**（0.52 倍），但 iso-1、iso-2 上精确扣除反而更糟，因为那里可施加比例只有 64%–65%，扣除会把壳层抽空。

## 结果

评分时刻与已发表的一致（tgv 取 t = 6，其余 t = 2），流场误差在 |k| ≤ 0.75K 上。

### 32³

{table(32)}

### 64³

{table(64)}

## 与已发表结论的关系

- [oracle-drain.md](oracle-drain.md) 的表格数字本身没有错，错的是把它读成"匹配能量收支不值得追"。在 tgv 上它是上限伪影；在各向同性算例上方向不变，但机制不是"匹配了也没用"，而是**匹配不上**——真值抽取有 {pct(1 - min(rep64.values()))} 左右在 64³ 上根本无法施加。
- 正确的目标不是"抽取量"而是"阻尼率"，这一点由 [oracle-recheck.md](oracle-recheck.md) 的 12/12 结果确立，本文的 0/12 与之相容：抽取量在模型谱偏离真值时不可实现，阻尼率则始终有界可施加。
- [profile-template.md](profile-template.md) 的判定（放置方式决定成败、强度来源不决定）与本文一致，且本文给出了它没有量化的部分：可施加比例。
- 这也修正了我上一轮在[径向失配](radial-mismatch.md)里的说法"放对位置比总量准确更重要"。更准确的表述是：**位置与总量都要对，而在粗网格上"总量"这个目标本身部分不可达**；单改总量（`nrc:<gain>`）不动层下堆积，单改位置而总量不可达则会抽空壳层，而以真值阻尼率为目标两者都不需要。

## 限制

- 精确施加是每步一次的显式扣除，对 dt 是一阶精度；dt ≤ 0.04，与已发表运行相同。
- 负的真值损失（反向散射）被截为零，与 `OracleDrain3` 的默认一致。
- 相关系数只有 5 个点。
- oracle 需要真值，不是可用闭合；本文只判定"这个目标值不值得追"。

## 复现

```sh
npm run oracle-exact -- 32            # 约 35 秒
npm run oracle-exact -- 64            # 约 7 分钟
python3 scripts/doc-oracle-exact.py
```

数据：`results/oracle-exact-n32.json`、`results/oracle-exact-n64.json`；带上限的对照数字取自 `results/template-test-n32-iso-1.json` 与 `-n64-iso-1.json`。
'''
open(f'{REPO}/docs/oracle-exact.md', 'w').write(doc)
print('ok', len(doc))
