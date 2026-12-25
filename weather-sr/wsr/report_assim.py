"""Turn results/assim_*.json into results/RESULTS_ASSIM.md, judging the preregistered
criteria mechanically.  Optionally also write the dashboard's combined JSON.

    python -m wsr.report_assim [--dashboard dashboard/src/data/assim.json]
"""
import argparse
import json
import os

SPLITS = [("namerica", "北美（确认区域）"), ("eastasia", "东亚（确认区域）"), ("main", "全球随机留出站"),
          ("southern", "南半球（开发区域）"), ("europe", "欧洲（开发区域）")]
METHODS = ["wn2_lapse", "geo", "oceq", "oceq_aug", "da", "da_nogate", "oceq_own", "da_own"]
LEADS = ["6", "24", "72", "120"]


def verdicts(res):
    conf = ["namerica", "eastasia"]
    h1 = [(s, l, res[s]["reductions"]["da_vs_geo"][l]) for s in conf for l in LEADS]
    h2 = [("main", l, res["main"]["reductions"]["da_vs_oceq"][l]) for l in LEADS]
    h3 = [(s, res[s]["scores"]["da"]["crps_all"], res[s]["scores"]["oceq_aug"]["crps_all"]) for s in conf]
    return {
        "H1": {"pass": all(v[1] > -0.5 for *_, v in h1), "count": sum(v[1] > -0.5 for *_, v in h1), "of": len(h1)},
        "H2": {"pass": all(v[0] > -1 for *_, v in h2), "count": sum(v[0] > -1 for *_, v in h2), "of": len(h2)},
        "H3": {"pass": all(a < b for _, a, b in h3), "count": sum(a < b for _, a, b in h3), "of": len(h3)},
    }


def table(header, rows):
    return "\n".join(["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
                     + ["| " + " | ".join(r) + " |" for r in rows])


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--results", default="results")
    p.add_argument("--dashboard")
    a = p.parse_args()
    res = {s: json.load(open(f"{a.results}/assim_{s}.json")) for s, _ in SPLITS
           if os.path.exists(f"{a.results}/assim_{s}.json")}
    v = verdicts(res)
    out = ["# DA-OCEQ：可微分资料同化的站点查询头", "",
           "由 `python -m wsr.report_assim` 从 `results/assim_*.json` 生成，请勿手改。",
           "判定标准见 [../PREREGISTRATION.md](../PREREGISTRATION.md)。只评 2 米气温；底层预报是 WeatherNext 2 的 2022 年回报；",
           "**没有与 WeatherNext 3 做任何直接比较。**", "", "## 预注册判定", ""]
    names = {"H1": "确认区域上相对静态头不变差（区间下界 > −0.5%）", "H2": "随机留出站上相对注意力头不差超过 1%",
             "H3": "确认区域上优于稀疏增广注意力头"}
    out.append(table(["假设", "内容", "通过格数", "结论"],
                     [[k, names[k], f"{x['count']}/{x['of']}", "成立" if x["pass"] else "**不成立**"] for k, x in v.items()]))
    for split, title in SPLITS:
        if split not in res:
            continue
        r = res[split]
        out += ["", f"## {title}", "",
                f"留出站 {r['unseen_stations']} 个，到最近训练站的中位距离 {r['median_nearest_km']:.0f} km，样本 {r['samples']}。", "",
                "公平 CRPS（K，越低越好；2 个种子按样本平均）：", ""]
        ms = [m for m in METHODS if m in r["scores"]]
        out.append(table(["方法"] + [f"{l} h" for l in LEADS] + ["合并"],
                         [[m] + [f"{r['scores'][m][l]['crps']:.3f}" for l in LEADS] + [f"{r['scores'][m]['crps_all']:.3f}"]
                          for m in ms]))
        out += ["", "CRPS 降幅 %（正数表示前者更好；方括号为 95% 区间）：", ""]
        pairs = [k for k in ("da_vs_geo", "da_vs_oceq", "da_vs_oceq_aug", "da_nogate_vs_geo", "da_own_vs_oceq_own",
                             "da_vs_wn2_lapse") if k in r["reductions"]]
        out.append(table(["对比"] + [f"{l} h" for l in LEADS],
                         [[k.replace("_vs_", " 对 ")] + [f"{c:+.1f} [{lo:+.1f}, {hi:+.1f}]" for c, lo, hi in
                                                        (r["reductions"][k][l] for l in LEADS)] for k in pairs]))
    with open(f"{a.results}/RESULTS_ASSIM.md", "w") as f:
        f.write("\n".join(out) + "\n")
    print(v)
    if a.dashboard:
        slim = {s: {k: r[k] for k in ("scores", "reductions", "unseen_stations", "median_nearest_km", "samples")}
                for s, r in res.items()}
        os.makedirs(os.path.dirname(a.dashboard), exist_ok=True)
        with open(a.dashboard, "w") as f:
            json.dump(slim, f, separators=(",", ":"))


if __name__ == "__main__":
    main()
