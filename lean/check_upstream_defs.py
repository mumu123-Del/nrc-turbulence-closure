#!/usr/bin/env python3
"""Compare the definitions transcribed in NS/Bridge.lean with upstream Challenge.lean.
usage: python3 check_upstream_defs.py path/to/navier-stokes/lean/Challenge.lean"""
import pathlib, re, sys

up = pathlib.Path(sys.argv[1]).read_text()
mine = (pathlib.Path(__file__).parent / "NS/Bridge.lean").read_text()

def get(src, name):
    m = re.search(r"^(?:def|abbrev|structure) " + name + r"\b.*?(?=\n\n|\Z)", src, re.M | re.S)
    return " ".join(m.group(0).split()) if m else None

names = ["Space", "unitVector", "divergenceAt", "sumSecondPartialsAt", "gradientAt",
         "advectionAt", "IsSmoothSolution", "BreakdownOnTorus"]
bad = [n for n in names if get(up, n) is None or get(up, n) != get(mine, n)]
print("MISMATCH: " + ", ".join(bad) if bad else "all %d definitions identical" % len(names))
sys.exit(1 if bad else 0)
