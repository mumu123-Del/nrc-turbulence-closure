"""results*.json -> verdicts for every preregistered hypothesis and the dashboard's report.json.

    python report.py OUT.json
"""
import hashlib
import json
import os
import sys

import numpy as np

from common import LEADS, stations

HERE = os.path.dirname(os.path.abspath(__file__))
R = f"{HERE}/results"
load = lambda n: json.load(open(f"{R}/{n}.json")) if os.path.exists(f"{R}/{n}.json") else None
YES, PART, NO = "成立", "部分成立", "不成立"
T = {"known": "已知站", "unseen": "留出站"}


def verdict(flags):
    return YES if all(flags) else (PART if any(flags) else NO)


def build():
    r1, r2, d1, d2 = (load(n) for n in ("results", "results_v2", "dsd", "dsd_v2"))
    hyps, rows = [], []
    add = lambda c, s, v, d: hyps.append(dict(code=c, statement=s, verdict=v, detail=d))
    if r1:
        g = {t: r1["tracks"][t]["groups"] for t in T}

        def cmp(t, grp, other):  # v1 full minus `other`: mean and 95 % CI
            o = g[t][grp]
            lo, hi = o[other]["full_minus_this_ci"]
            return o["full"]["crps"] - o[other]["crps"], lo, hi

        fmt = lambda x: f"{x[0]:+.3f} [{x[1]:+.3f}, {x[2]:+.3f}]"
        h1 = [cmp("known", f"lead{L}", "wn3") for L in LEADS]
        red = -h1[0][0] / g["known"]["lead1"]["wn3"]["crps"]
        add("H1", "v1：已知站各时效 CRPS 低于 WN3，且 1 小时降低 ≥10%", verdict([x[2] < 0 for x in h1] + [red >= 0.10]),
            "；".join(f"{L}h {fmt(x)}" for L, x in zip(LEADS, h1)) + f"；1h 降幅 {red:.1%}")
        x = cmp("unseen", "all", "wn3")
        add("H2", "v1：留出站合并 CRPS 低于 WN3", verdict([x[2] < 0]), fmt(x))
        for code, other, text, tracks in (("H3", "nosat", "去掉卫星多波段后变差", T), ("H4", "noaero", "去掉气溶胶后变差", T),
                                          ("H5", "nostatic", "去掉 Sentinel-2/Landsat 后留出站变差", ["unseen"]),
                                          ("H6", "linear", "深度模型优于线性订正", T)):
            xs = {t: cmp(t, "all", other) for t in tracks}
            add(code, f"v1：{text}", verdict([x[2] < 0 for x in xs.values()]),
                "full − 对照： " + "；".join(f"{T[t]} {fmt(x)}" for t, x in xs.items()))
    if d1:
        lo, hi = d1["auc_difference_ci"]
        add("H7", "雨滴谱站：16 波段判雨 AUC 高于单一 10.3 µm", verdict([lo > 0]),
            f"AUC {d1['all16']['auc']:.3f} 对 {d1['ir103']['auc']:.3f}，差值区间 [{lo:+.3f}, {hi:+.3f}]，n={d1['all16']['n']}")
    if r2:
        def c2(t, grp, pair):
            return r2["tracks"][t][grp]["diff_ci"][pair]

        fmt = lambda x: f"{x[0]:+.3f} [{x[1]:+.3f}, {x[2]:+.3f}]"
        xs = {t: c2(t, "all", "v2-v1") for t in T}
        add("H8", "Δ2 的 CRPS 低于 v1", verdict([x[2] < 0 for x in xs.values()]),
            "；".join(f"{T[t]} {fmt(x)}" for t, x in xs.items()))
        k = [c2("known", f"lead{L}", "v2-wn3") for L in LEADS]
        u = c2("unseen", "all", "v2-wn3")
        add("H9", "Δ2 的 CRPS 低于 WN3 原始（已知站各时效、留出站合并）", verdict([x[2] < 0 for x in k + [u]]),
            "；".join(f"{L}h {fmt(x)}" for L, x in zip(LEADS, k)) + f"；留出站 {fmt(u)}")
        x = c2("unseen", "all", "v2net-v2net_noterrain")
        add("H10", "去掉地形特征后留出站变差", verdict([x[2] < 0]), f"有地形 − 无地形 {fmt(x)}")
        xs = {t: c2(t, "lead1", "v2net-v2net_noadv") for t in T}
        add("H11", "去掉云动外推后 1 小时时效变差", verdict([x[2] < 0 for x in xs.values()]),
            "；".join(f"{T[t]} {fmt(x)}" for t, x in xs.items()))
        for t in T:
            for grp, o in r2["tracks"][t].items():
                for m, v in o.items():
                    if m not in ("n", "diff_ci", "v2_nocal"):
                        rows.append(dict(track=t, grp=grp, model=m, crps=v["crps"], mae=v["mae"], cover80=v["cover80"],
                                         n=o["n"]))
    if d2:
        lo, hi = d2["auc_difference_ci"]
        a, b = d2["bands16_change_aerosol"], d2["bands16"]
        add("H12", "16 波段+1 小时变化+气溶胶 判雨优于仅 16 波段", verdict([lo > 0]),
            f"AUC {a['auc']:.3f} 对 {b['auc']:.3f}，差值区间 [{lo:+.3f}, {hi:+.3f}]，n={a['n']}")
        lo, hi = a["Dm_diff_ci"]
        add("H13", "同一特征反演雨滴直径 Dm 优于训练集平均值", verdict([hi < 0]),
            f"MAE {a['Dm_mae']:.3f} mm 对 {a['Dm_mae_train_mean']:.3f} mm，差值区间 [{lo:+.3f}, {hi:+.3f}]，n={a['Dm_n']}")

    st = []
    if r2:
        from model import crps
        p1, p2 = np.load(f"{R}/test_predictions.npz"), np.load(f"{R}/v2_predictions.npz")
        per = {}
        for t in T:
            s, y = p1[f"{t}_station"], p1[f"{t}_y"]
            cw, co = crps(p1[f"{t}_wn3"], y), crps(p2[f"{t}_v2"], y)
            for k in np.unique(s):
                per[int(k)] = (round(float(cw[s == k].mean()), 3), round(float(co[s == k].mean()), 3))
        st = [dict(code=x["id"], name=x["name"], region=x["region"], lat=x["lat"], lon=x["lon"], unseen=x["unseen"],
                   crpsWn3=per.get(i, (None, None))[0], crpsV2=per.get(i, (None, None))[1])
              for i, x in enumerate(stations())]
    inits = r1["n_inits"] if r1 else {}
    body = dict(meta=dict(inits=inits, blendWeight=r2["blend_weight_gbm"] if r2 else 0,
                          notes=json.load(open(f"{R}/notes.json")) if os.path.exists(f"{R}/notes.json") else []),
                metrics=rows, hypotheses=hyps, stations=st)
    body["version"] = hashlib.sha1(json.dumps(body, sort_keys=True).encode()).hexdigest()[:12]
    return body


if __name__ == "__main__":
    b = build()
    json.dump(b, open(sys.argv[1], "w"), ensure_ascii=False, separators=(",", ":"))
    for h in b["hypotheses"]:
        print(h["code"], h["verdict"], h["detail"])
