"""Write results/RESULTS_ROUND2.md from the round-2 JSON reports.

    python -m wsr.report2
"""
import json
import os

NAMES = {"2m_temperature": "T2m (K)", "10m_u_component_of_wind": "U10 (m/s)",
         "10m_v_component_of_wind": "V10 (m/s)", "mean_sea_level_pressure": "MSLP (Pa)"}
REGIONS = {"eastasia": "东亚", "europe": "欧洲", "namerica": "北美"}
METHODS = {"fgn": "WeatherNext 2 原始", "pixel": "逐格点校准", "neural_ea": "神经校准（只训东亚）",
           "neural_all": "神经校准（三区域）", "hybrid": "混合（本框架）", "native": "原生 0.25°",
           "coarse_bicubic": "1.5° + 双三次", "coarse_downscaled": "1.5° + 守恒降尺度"}


def load(name):
    path = f"results/{name}.json"
    return json.load(open(path)) if os.path.exists(path) else None


def fmt(x):
    return f"{x:.1f}" if x >= 100 else f"{x:.2f}" if x >= 10 else f"{x:.3f}"


def interval(v):
    return [f"{100 * c:+.1f}% [{100 * a:+.1f}, {100 * b:+.1f}]" for c, a, b in zip(v["change"], v["low"], v["high"])]


def main():
    header = "| 方法 | " + " | ".join(NAMES.values()) + " |\n|---|---|---|---|---|"
    out = ["# 第二轮结果（由 `wsr.report2` 自动生成）", ""]

    def table(title, rows):
        out.extend([f"### {title}", "", header])
        out.extend("| " + " | ".join([name, *cells]) + " |" for name, cells in rows)
        out.append("")

    for name, label in [("fgn_t0", "HRES 分析场"), ("fgn_era5", "ERA5"),
                        ("fgn_t0_single_seed", "HRES 分析场，敏感性：8 个成员全部来自同一种子（不公平基线）")]:
        d = load(name)
        if not d:
            continue
        out.extend([f"## WeatherNext 2 校准，真值 {label}", "",
                    f"测试：2022 年 9–12 月 {d['test_inits']} 个起报时次；训练 {d['train_fields']} 个场。", ""])
        for region, r in d["regions"].items():
            table(f"{REGIONS[region]}：CRPS 相对原始预报（时效平均，95% 区间）",
                  [(METHODS[m], interval(v)) for m, v in r["vs_fgn"].items()])
            for i, lead in enumerate(d["leads"]):
                table(f"{REGIONS[region]}，{lead} h：CRPS",
                      [(METHODS[m], [fmt(x) for x in s["crps"][i]]) for m, s in r["methods"].items()])
            table(f"{REGIONS[region]}：离散/误差比（24 h / 72 h / 120 h）",
                  [(METHODS[m], [" / ".join(f"{s['spread_skill'][i][v]:.2f}" for i in range(3)) for v in range(4)])
                   for m, s in r["methods"].items()])

    chain = load("chain")
    if chain:
        out.extend(["## 粗分辨率（1.5°）成员 + 降尺度 对比 原生 0.25°", ""])
        for truth, regions in chain["truths"].items():
            for region, r in regions.items():
                table(f"{REGIONS[region]}，真值 {truth}：CRPS 相对原生（时效平均）",
                      [(METHODS[m], interval(v)) for m, v in r["vs_native"].items()])

    adv = load("advanced")
    if adv:
        out.extend(["## 组件消融（ERA5 2020–2021）", ""])
        for region, r in adv["regions"].items():
            table(f"{REGIONS[region]}：CRPS",
                  [(m, [fmt(x) for x in r[m]["crps"]]) for m in ("ours_block", "ours_sec", "fgn_style")])
            table(f"{REGIONS[region]}：相对变化（95% 区间）",
                  [(k, interval(v)) for k, v in r["_vs"].items()])
            table(f"{REGIONS[region]}：离散度网格纹比值（1 = 无）",
                  [(m, [f"{x:.2f}" for x in r[m]["edge_jump_ratio"]])
                   for m in ("truth", "ours_block", "ours_sec", "fgn_style")])
    open("results/RESULTS_ROUND2.md", "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
