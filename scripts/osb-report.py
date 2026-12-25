#!/usr/bin/env python3
"""Builds the tables in docs/osb.md from results/basis/. Run from the repository root."""
import json, glob, os, re, statistics as st

rows = []
for path in glob.glob('results/basis/d*-n*.json'):
    rows.append(json.load(open(path)))
rows.sort(key=lambda r: (r['d'], r['n']))
tables = {}

out = ['| d | 网格 | 截断 K | 初始能量 | 终时刻 | 终能量 | 能量损失 | 非线性项做功 | 步数 | 耗时 |', '|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|']
for r in rows:
    first, last = r['rows'][0], r['rows'][-1]
    initial = r.get('initialEnergy', first['energy'])
    span = r.get('span', r['rows'][-1]['time'])
    K = (r['n'] - 1) // 3
    out.append(f"| {r['d']} | {r['n']} | {K} | {initial:.4f} | {last['time']:.2f} | {last['energy']:.4f} | {100 * (1 - last['energy'] / initial):.1f}% | {max(abs(x['nonlinearPower']) for x in r['rows']):.1e} | {last['steps']} | {r.get('seconds', 0):.0f} s |")
tables['runs'] = '\n'.join(out)

out = ['| d | 网格 | 能谱斜率（后半段） | 最终总能量中高波数份额 |', '|---:|---|---:|---:|']
for r in rows:
    spectrum = r['rows'][-1]['spectrum']
    K = len(spectrum) - 1
    ks = range(max(2, K // 2 + 1), K + 1)
    if len(ks) >= 2 and all(spectrum[k] > 0 for k in ks) and all(spectrum[k] >= spectrum[k + 1] for k in range(K // 2 + 1, K)):
        xs = [__import__('math').log(k) for k in ks]
        ys = [__import__('math').log(spectrum[k]) for k in ks]
        mx, my = st.mean(xs), st.mean(ys)
        slope = -sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
        tail = sum(spectrum[K // 2 + 1:]) / sum(spectrum)
        out.append(f"| {r['d']} | {r['n']} | {slope:.2f} | {100 * tail:.1f}% |")
    elif len(ks) >= 2 and all(spectrum[k] > 0 for k in ks):
        tail = sum(spectrum[K // 2 + 1:]) / sum(spectrum)
        out.append(f"| {r['d']} | {r['n']} | 非单调，不拟合 | {100 * tail:.1f}% |")
    else:
        out.append(f"| {r['d']} | {r['n']} | 无可用拟合区间 | — |")
tables['spectra'] = '\n'.join(out)

comparisons = [json.loads(l) for l in open('results/basis/compare.jsonl') if l.startswith('{')]
out = ['| d | 网格 | 约化 vs 笛卡儿 | 初场 vs 独立实现 |', '|---:|---:|---:|---:|']
for r in comparisons:
    independent = '—' if r['initialVersusIndependent'] is None else '%.1e' % r['initialVersusIndependent']
    out.append(f"| {r['d']} | {r['n']} | {r['reducedVersusCartesian']:.1e} | {independent} |")
tables['compare'] = '\n'.join(out)
verification = [json.loads(l) for l in open('results/basis/verification.jsonl') if l.startswith('{')]
out = ['| d | 基正交性 | 基无散性 | 投影误差 | 非线性项做功 | 能量残差（两个步长） |', '|---:|---:|---:|---:|---:|---:|']
for r in verification:
    if r['check'] == 'basis':
        out.append(f"| {r['d']} | {r['worstOrthogonality']:.1e} | {r['worstSolenoidal']:.1e} | {r['worstProjection']:.1e} | — | — |")
    else:
        out.append(f"| {r['d']} | — | — | — | {r['nonlinearPower']:.1e} | {r['budgetResiduals'][0]:.1e} / {r['budgetResiduals'][1]:.1e} |")
tables['verification'] = '\n'.join(out)

path = 'docs/osb.md'
text = open(path).read()
for name, body in tables.items():
    text, count = re.subn(rf'(<!-- table:{name} -->\n).*?(<!-- /table -->)', lambda m: m.group(1) + '\n' + body + '\n\n' + m.group(2), text, flags=re.S)
    if count != 1:
        raise SystemExit(f'table:{name} appears {count} times')
open(path, 'w').write(text)
print(f'{path}: {len(tables)} tables')
