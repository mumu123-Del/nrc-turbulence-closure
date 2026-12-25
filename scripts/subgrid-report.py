#!/usr/bin/env python3
"""Fills the tables of docs/subgrid-3d.md from results/subgrid/. Run from the repository root:

    python3 scripts/subgrid-report.py

Every block between <!-- table:NAME --> and <!-- /table --> is replaced."""
import json, math, re, statistics as st

D = 'results/subgrid/'
lines = lambda name: [json.loads(l) for l in open(D + name) if l.startswith('{')]
les = {(r['case'], r['n'], r['closure']): r for r in lines('les.jsonl')}
at = lambda r, t, key: next(x[key] for x in r['rows'] if abs(x['time'] - t) < 1e-6)
mean = lambda v: sum(v) / len(v)
NAMES = {'none': '不加闭合', 'nrc': 'NRC（原闭合）', 'dynamic': '动态 Smagorinsky', 'chollet-lesieur': 'Chollet–Lesieur',
         'spectral-dynamic': 'spectral-dynamic', 'slope': '斜率闭合', 'edqnm': '**在线 EDQNM**'}
GROUPS = [('TGV（设计）', ['tgv'], 6, 10), ('iso-1（设计）', ['iso-1'], 2, 5), ('iso-2、3（检验）', ['iso-2', 'iso-3'], 2, 5), ('thin-4、5（检验）', ['thin-4', 'thin-5'], 2, 5)]
tables = {}


def score(n, value):
    out = ['| 闭合 | ' + ' | '.join(g[0] for g in GROUPS) + ' |', '|---|' + '---:|' * len(GROUPS)]
    for spec, label in NAMES.items():
        cells = []
        for _, cases, early, late in GROUPS:
            runs = [les[(c, n, spec)] for c in cases]
            cells.append(value(runs, early, late))
        out.append(f'| {label} | ' + ' | '.join(cells) + ' |')
    return '\n'.join(out)


for n in (64, 32):
    tables[f'spectrum{n}'] = score(n, lambda runs, a, b: f"{mean([x['spectrumError'] for r in runs for x in r['rows']]):.2f}")
    tables[f'error{n}'] = score(n, lambda runs, a, b: f"{100 * mean([at(r, a, 'error') for r in runs]):.1f}%")
    tables[f'budget{n}'] = score(n, lambda runs, a, b: f"{100 * mean([at(r, b, 'energy') for r in runs]):.0f}% / {100 * mean([at(r, b, 'tail') for r in runs]):.0f}%")

truth = {c: json.load(open(f'{D}{c}.json')) for c in ('tgv', 'iso-1', 'iso-2', 'iso-3', 'thin-4', 'thin-5')}


def loss(case, t, K):
    row = next(r for r in truth[case]['rows'] if abs(r['time'] - t) < 1e-6)
    return row, next(c for c in row['cuts'] if c['K'] == K)


def slope(row, K):
    ks = range(K // 2 + 1, K + 1)
    xs, ys = [math.log(k) for k in ks], [math.log(row['spectrum'][k]) for k in ks]
    return -sum((x - mean(xs)) * (y - mean(ys)) for x, y in zip(xs, ys)) / sum((x - mean(xs)) ** 2 for x in xs)


prior = {}
for r in lines('apriori.jsonl'):
    prior.setdefault((r['case'], r['K'], round(r['time'], 2)), {'flux': r['resolvedFlux'], 'loss': {}})['loss'].update(r['loss'])
SPECS = ['nrc', 'dynamic', 'chollet-lesieur', 'spectral-dynamic', 'slope', 'edqnm']
out = ['| 算例 | K | 谱斜率 | ' + ' | '.join(NAMES[s].strip('*') for s in SPECS) + ' |', '|---|---:|---:|' + '---:|' * len(SPECS)]
for case, start in (('iso-1', 1.5), ('tgv', 3), ('tgv', 7)):
    stop = 6 if (case, start) == ('tgv', 3) else 99
    for K in (10, 21):
        keys = [k for k in prior if k[0] == case and k[1] == K and start <= k[2] <= stop]
        ratio = {s: [sum(prior[k]['loss'][s]) / sum(loss(case, k[2], K)[1]['loss']) for k in keys] for s in SPECS}
        n = [slope(loss(case, k[2], K)[0], K) for k in keys]
        name = {('iso-1', 1.5): 'iso-1，t ≥ 1.5', ('tgv', 3): 'TGV 过渡段，t = 3–6', ('tgv', 7): 'TGV 充分发展，t ≥ 7'}[(case, start)]
        out.append(f'| {name} | {K} | {min(n):.1f}–{max(n):.1f} | ' + ' | '.join(f'{st.median(v):.2f}' for v in ratio.values()) + ' |')
tables['apriori'] = '\n'.join(out)

# Energy balance of the band (0.8K, K]: what the flux into it overstates, term by term.
out = ['| 算例 | K | 只用通量 | 扣除分子黏性 | 再扣除 dE/dt |', '|---|---:|---:|---:|---:|']
for case, start in (('iso-1', 1), ('iso-2', 1), ('iso-3', 1), ('tgv', 3)):
    for K in (10, 14, 21):
        w = round(0.8 * K)
        band = range(w + 1, K + 1)
        rows = truth[case]['rows']
        found = [[], [], []]
        for a, b, c in zip(rows, rows[1:], rows[2:]):
            key = (case, K, round(b['time'], 2))
            if b['time'] < start or key not in prior:
                continue
            cut = next(x for x in b['cuts'] if x['K'] == K)
            exact = sum(cut['loss'][k] for k in band)
            flux = prior[key]['flux'][w]
            viscous = truth[case]['viscosity'] * sum(cut['weight'][k] for k in band)
            change = sum(c['spectrum'][k] - a['spectrum'][k] for k in band) / (c['time'] - a['time'])
            for i, v in enumerate((flux, flux - viscous, flux - viscous - change)):
                found[i].append(v / exact)
        out.append(f'| {case} | {K} | ' + ' | '.join(f'{st.median(v):.2f}（{min(v):.2f}–{max(v):.2f}）' for v in found) + ' |')
tables['balance'] = '\n'.join(out)

theory = lines('edqnm.jsonl')
out = ['| 算例 | K = 10 | K = 14 | K = 21 | 剖面 R²（中位数） |', '|---|---:|---:|---:|---:|']
for case in truth:
    start = 5 if case == 'tgv' else 1.5
    rows = [r for r in theory if r['case'] == case and r['time'] >= start]
    cell = lambda K: (lambda v: f'{st.median(v):.2f}（{min(v):.2f}–{max(v):.2f}）')([r['theory'] / r['exact'] for r in rows if r['K'] == K])
    out.append(f"| {case} | {cell(10)} | {cell(14)} | {cell(21)} | {st.median(r['profile'] for r in rows):.2f} |")
tables['theory'] = '\n'.join(out)


def peak(r):
    s = r['series']
    total = [x['viscous'] + x['closure'] for x in s]
    i = max(range(len(total)), key=total.__getitem__)
    if i in (0, len(total) - 1):
        return f"{total[i]:.4f} | {s[i]['time']:.2f}（边界） | {s[-1]['energy']:.4f}"
    a, b, c = total[i - 1], total[i], total[i + 1]
    shift = 0.5 * (a - c) / (a - 2 * b + c)
    return f"{b - 0.25 * (a - c) * shift:.4f} | {s[i]['time'] + 0.25 * shift:.2f} | {s[-1]['energy']:.4f}"


old = json.load(open('results/three-d.json'))
runs = [(128, 'none', '不加闭合（参考）'), (64, 'none', NAMES['none']), (64, 'adaptive', NAMES['nrc'])]
out = ['| 网格 | 闭合 | 耗散峰值 | 峰值时刻 | t = 10 的能量 |', '|---|---|---:|---:|---:|']
for n, spec, label in runs:
    out.append(f"| {n}³ | {label} | {peak(next(r for r in old['taylorGreen'] if r['n'] == n and r['closure'] == spec))} |")
for r in lines('peak.jsonl'):
    if r['n'] == 64:
        out.append(f"| 64³ | {NAMES[r['closure']]} | {peak(r)} |")
tables['peak'] = '\n'.join(out)

out = ['| 闭合 | ' + ' | '.join(f'ν = {v}，{n}³' for v in ('0.004', '0.002') for n in (64, 32)) + ' |', '|---|' + '---:|' * 4]
hills = {('terrain', r['n'], r['closure']): r for r in old['terrain']} | {('terrainRough', r['n'], r['closure']): r for r in old['terrainRough']}
for r in lines('hill.jsonl'):
    hills[(r['flow'], r['n'], r['closure'])] = r
for spec, label in NAMES.items():
    cells = [hills[(f, n, 'adaptive' if spec == 'nrc' else spec)] for f in ('terrain', 'terrainRough') for n in (64, 32)]
    out.append(f'| {label} | ' + ' | '.join(f"{100 * at(r, 6, 'error'):.1f}% / {100 * at(r, 6, 'energy'):.0f}% / {100 * at(r, 6, 'tail'):.0f}%" for r in cells) + ' |')
tables['hill'] = '\n'.join(out)

nd = [r for r in lines('dimension.jsonl') if r['time'] >= 1]
out = ['| d | K | 谱斜率 | 实测 κ / 三维定律 | 壳层份额的最大偏差 | 测点 |', '|---:|---:|---:|---:|---:|---:|']
for d in (3, 4):
    for K in (5, 6, 7):
        x = [r for r in nd if r['d'] == d and r['K'] == K]
        q = [r['kappaMeasured'] / r['kappaPredicted'] for r in x]
        dev = st.median(max(abs(a - b) for a, b in zip(r['share'], r['sharePredicted'])) for r in x)
        out.append(f"| {d} | {K} | {min(r['slope'] for r in x):.1f}–{max(r['slope'] for r in x):.1f} | {st.median(q):.2f}（{min(q):.2f}–{max(q):.2f}） | {dev:.3f} | {len(x)} |")
tables['dimension'] = '\n'.join(out)
out = ['| 16⁴ 网格 | 误差 t = 1 | t = 2 | t = 3 | 截断附近能量 t = 3 |', '|---|---:|---:|---:|---:|']
label4 = {'none': '不加闭合', 'slope': '斜率闭合，三维常数', 'slope:1.5': '斜率闭合，κ × 1.5（文献常数）', 'fixed:4:1': '固定黏性，该算例上挑选的最优'}
for r in lines('les4d.jsonl'):
    out.append(f"| {label4[r['closure']]} | " + ' | '.join(f"{100 * at(r, t, 'error'):.1f}%" for t in (1, 2, 3)) + f" | {100 * at(r, 3, 'tail'):.0f}% |")
tables['les4d'] = '\n'.join(out)

if __name__ == '__main__':
    path = 'docs/subgrid-3d.md'
    text = open(path).read()
    for name, body in tables.items():
        text, count = re.subn(rf'(<!-- table:{name} -->\n).*?(<!-- /table -->)', lambda m: m.group(1) + '\n' + body + '\n\n' + m.group(2), text, flags=re.S)
        if count != 1:
            raise SystemExit(f'table:{name} appears {count} times in {path}')
    unknown = set(re.findall(r'<!-- table:(\w+) -->', text)) - set(tables)
    if unknown:
        raise SystemExit(f'unknown tables {unknown}')
    open(path, 'w').write(text)
    print(f'{path}: {len(tables)} tables')
