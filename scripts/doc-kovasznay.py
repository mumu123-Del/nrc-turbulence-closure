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
