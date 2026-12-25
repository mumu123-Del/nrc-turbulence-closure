#!/usr/bin/env python3
"""Check, in exact rational arithmetic, that the certified intervals cover [2.4375, A*] without gaps
and that the Lei-Lin small-data bound covers [0, 2.4375]."""
import json, glob, sys, os
from fractions import Fraction as F
os.chdir(os.path.dirname(os.path.abspath(__file__)))
rows = [json.loads(l) for f in glob.glob("results/seg*.jsonl") for l in open(f) if l.strip()]
assert all(r["ok"] for r in rows)
start = F(39, 16)
# symmetrised Lei-Lin: ||u0||_{-1} = A*sqrt(2/3) < 2  <=>  2 A^2 < 12
assert 2 * start**2 < 12, "Lei-Lin does not reach the first interval"
rows.sort(key=lambda r: r["A0"])
reach = start
for r in rows:
    A0, h = F(r["A0"]), F(r["h"])          # exact values of the doubles used by the prover
    assert A0 - h <= reach, f"gap between {float(reach)} and {float(A0-h)}"
    reach = max(reach, A0 + h)
print(f"OK: {len(rows)} intervals; every A in [0, {float(reach)}] is covered")
print(f"||u0||_-1 / nu at the top end = {float(reach)*(2/3)**0.5:.3f}")
json.dump({"A_max": float(reach), "start": float(start), "intervals": rows}, open("results/coverage.json", "w"))
