#!/usr/bin/env python3
"""Generate docs/regularity-certificate.md from doc.template.md and results/*.json."""
import json
import pathlib

root = pathlib.Path(__file__).resolve().parent
rows = [json.loads(p.read_text()) for p in sorted((root / "results").glob("*.json"))]
order = {"tg": 0, "rand": 1, "abc": 2}
rows.sort(key=lambda d: (order[d["ic"]], d["amp"], d["seed"]))

head = ["| 初值 | A | ‖u₀‖₋₁/ν | 结果 | N | T | Λ | 误差界 | 邻域半径 r |", "|---|---:|---:|---|---:|---:|---:|---:|---:|"]
body = []
for d in rows:
    name = d["ic"] + (f"（种子 {d['seed']}）" if d["ic"] == "rand" else "")
    ok = d["certified"]
    body.append(
        f"| {name} | {d['amp']:g} | {d['u0_over_nu']:.2f} | {'**已证**' if ok else '未能证明（对照）'} | {d['N']} | "
        f"{d['T']:.3f} | {d['Lambda']:.2f} | {d['error_bound']:.2g} | {format(d['ball_radius'], '.2g') if ok else '—'} |"
    )
    if ok:  # sanity: the acceptance inequality must hold in the stored record
        assert d["vT_chi_m1"] + d["error_bound"] < d["nu"], d
text = (root / "doc.template.md").read_text().replace("<!--TABLE-->", "\n".join(head + body))
(root.parent / "docs").mkdir(exist_ok=True)
(root.parent / "docs" / "regularity-certificate.md").write_text(text)
print(f"{len(rows)} records, {sum(d['certified'] for d in rows)} certified")
