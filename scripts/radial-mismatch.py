#!/usr/bin/env python3
"""Where each closure removes energy, against where the truth removes it.

Reads the exact per-shell subgrid loss measured from the 128^3 DNS
(results/subgrid/<case>.json) and the per-shell drain of every closure applied
to that same field (results/subgrid/apriori.jsonl), then writes
results/radial-mismatch.json. Totals alone cannot distinguish "too much" from
"misplaced"; the shares below the layer and in the top shells can.
"""
import json, math, os
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WINDOWS = {'iso-1': 1.5, 'iso-2': 1.5, 'iso-3': 1.5, 'tgv': 7.0}

def correlation(a, b):
    ma, mb = sum(a) / len(a), sum(b) / len(b)
    num = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    den = math.sqrt(sum((x - ma) ** 2 for x in a) * sum((y - mb) ** 2 for y in b))
    return num / den if den > 0 else float('nan')

apriori = [json.loads(l) for l in open(f'{REPO}/results/subgrid/apriori.jsonl')]
out = []
for case, start in WINDOWS.items():
    truth = json.load(open(f'{REPO}/results/subgrid/{case}.json'))
    rows = [r for r in truth['rows'] if r['time'] >= start]
    if not rows:
        continue
    for cut in truth['rows'][0]['cuts']:
        K = cut['K']
        index = next(i for i, c in enumerate(truth['rows'][0]['cuts']) if c['K'] == K)
        real = [sum(r['cuts'][index]['loss'][k] for r in rows) / len(rows) for k in range(K + 1)]
        total_real = sum(real)
        if total_real <= 0:
            continue
        layer = int(round(0.85 * K))
        records = [r for r in apriori if r['case'] == case and r['K'] == K and r['time'] >= start]
        for name in sorted({c for r in records for c in r['loss']}):
            same = [r for r in records if name in r['loss']]
            drain = [sum(r['loss'][name][k] for r in same) / len(same) for k in range(K + 1)]
            total_drain = sum(drain)
            if total_drain <= 0:
                continue
            shells = [k for k in range(1, K + 1) if real[k] > 0.02 * total_real / K]
            # The same shares with every shell weighted by k^2, i.e. in enstrophy rather than
            # energy. Within a shell k^2 is nearly constant, so this is exact to that approximation.
            # It lets two and three dimensions be compared on the same invariant.
            w2 = [k * k for k in range(K + 1)]
            real_z = [a * b for a, b in zip(real, w2)]
            drain_z = [a * b for a, b in zip(drain, w2)]
            total_real_z = sum(real_z)
            total_drain_z = sum(drain_z)
            out.append({
                'ratioEnstrophy': total_drain_z / total_real_z,
                'realBelowLayerEnstrophy': sum(real_z[1:layer + 1]) / total_real_z,
                'drainBelowLayerEnstrophy': sum(drain_z[1:layer + 1]) / total_drain_z,
                'realTopEnstrophy': sum(real_z[K - 2:]) / total_real_z,
                'drainTopEnstrophy': sum(drain_z[K - 2:]) / total_drain_z,
                'case': case, 'K': K, 'window': [start, rows[-1]['time']], 'samples': len(same), 'closure': name,
                'ratio': total_drain / total_real,
                'realBelowLayer': sum(real[1:layer + 1]) / total_real,
                'drainBelowLayer': sum(drain[1:layer + 1]) / total_drain,
                'realTop': sum(real[K - 2:]) / total_real,
                'drainTop': sum(drain[K - 2:]) / total_drain,
                'correlation': correlation([real[k] for k in shells], [drain[k] for k in shells]),
                'shells': len(shells),
                'real': real, 'drain': drain,
            })
json.dump({'definition': 'per-shell energy drain of each closure against the exact subgrid loss, both averaged over the window',
           'runs': out}, open(f'{REPO}/results/radial-mismatch.json', 'w'))
for r in out:
    if r['closure'] in ('nrc', 'slope', 'edqnm'):
        print(f"{r['case']:6s} K={r['K']:2d} {r['closure']:6s} ratio {r['ratio']:5.2f}  below-layer real {r['realBelowLayer']:.2f} drain {r['drainBelowLayer']:.2f}  top3 real {r['realTop']:.2f} drain {r['drainTop']:.2f}  corr {r['correlation']:+.3f}")
