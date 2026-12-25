#!/usr/bin/env python3
"""Prints Lambda = Pi(k)/(k^(5/2) E(k)^(3/2)) and the local spectral slope from the forced 3-D runs
in data/forced3d/. Run from the repository root:  python3 scripts/lambda-scan.py n64 n64-v024 ...
A 'plateau' is the longest run of at least three shells over which Pi varies by less than 20%."""
import json, math, sys
for name in sys.argv[1:]:
    try:
        s = json.load(open(f'data/forced3d/{name}/stats.json'))
    except FileNotFoundError:
        continue
    if s['samples'] == 0:
        print(name, 'has no samples'); continue
    K, n = s['K'], s['samples']
    E = [v / n for v in s['sumE']]
    Pi = [v / n for v in s['sumPi']]
    eps = s['sumDissipation'] / n
    keta = (eps * s['viscosity'] ** -3) ** 0.25
    print(f"=== {name}: nu={s['viscosity']}, K={K}, t={s['time']:.0f}, samples={n}, eps={eps:.3f}, k_eta={keta:.1f}, K/k_eta={K / keta:.2f}")
    rows = []
    for k in range(3, K + 1):
        if E[k] <= 0 or Pi[k] <= 0: continue
        slope = math.log(E[k - 1] / E[k]) / math.log(k / (k - 1)) if E[k - 1] > 0 else float('nan')
        rows.append((k, Pi[k], Pi[k] / (k ** 2.5 * E[k] ** 1.5), slope))
    best = (0, None)
    for i in range(len(rows)):
        for j in range(i + 2, len(rows)):
            seg = rows[i:j + 1]; p = [x[1] for x in seg]
            if max(p) / min(p) < 1.2 and j - i + 1 > best[0]: best = (j - i + 1, (i, j))
    if best[0] >= 3:
        seg = rows[best[1][0]:best[1][1] + 1]; ls = [x[2] for x in seg]; sls = [x[3] for x in seg]
        print(f"  plateau k={seg[0][0]}..{seg[-1][0]} ({best[0]} shells): Lambda = {sum(ls) / len(ls):.3f} ({min(ls):.3f}-{max(ls):.3f}), slope {sum(sls) / len(sls):.2f}")
    else:
        print('  no plateau (Pi within 20% over >= 3 shells)')
    mid = [r for r in rows if 5 <= r[0] <= 9]
    if mid:
        print('  k = 5-9: slope ' + ', '.join(f'{x[3]:.1f}' for x in mid) + '  Lambda ' + ', '.join(f'{x[2]:.2f}' for x in mid))
