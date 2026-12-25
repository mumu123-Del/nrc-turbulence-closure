"""Turn results/metrics.json into results/RESULTS.md so that no number is typed by hand.

    python -m wsr.report --results results
"""
import argparse
import json

NAMES = {
    "bicubic": "双三次插值", "lapse": "插值 + 地形递减率", "pixel_regression": "逐格点线性回归",
    "plain": "普通残差 CNN", "cons": "CNN + 守恒", "cons_dtr": "CNN + 守恒 + 地形响应",
    "cons_prior": "CNN + 守恒 + 先验", "full": "CNN + 守恒 + 先验 + 地形响应",
    "ensemble": "CRPS 集合（含先验）", "ensemble_transfer": "CRPS 集合（可迁移）",
}
VARS = ["T2m (K)", "U10 (m/s)", "V10 (m/s)", "MSLP (Pa)"]
REGIONS = {"eastasia": "东亚（训练区域，2020–2021 独立年份）",
           "europe": "欧洲（未参与训练）", "namerica": "北美（未参与训练）"}


def table(rows, header):
    out = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    out += ["| " + " | ".join(r) + " |" for r in rows]
    return "\n".join(out)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--results", default="results")
    a = p.parse_args()
    r = json.load(open(f"{a.results}/metrics.json"))
    md = ["# 评测结果（由 `wsr.report` 自动生成）",
          f"\n每个区域 {r['test_samples']} 个测试时次；纬度加权；集合为 {r['members']} 个成员。"]
    for reg, methods in r["regions"].items():
        md.append(f"\n## {REGIONS[reg]}")
        for key, title in [("crps", "CRPS（单值方法即 MAE）"), ("rmse", "RMSE（集合取均值）"),
                           ("small_scale_power_ratio", "小尺度功率比（1 为理想；集合取单个成员）"),
                           ("conservation_max_error", "守恒最大误差（粗网格均值与输入之差，物理单位）")]:
            fmt = "{:.1e}" if key == "conservation_max_error" else "{:.3f}"
            md.append(f"\n### {title}\n")
            md.append(table([[NAMES[m]] + [fmt.format(v) for v in s[key]] for m, s in methods.items()],
                            ["方法"] + VARS))
        ss = [[NAMES[m]] + [f"{v:.2f}" for v in s["spread_skill"]]
              for m, s in methods.items() if "spread_skill" in s]
        if ss:
            md.append("\n### 离散度/误差比（1 为理想）\n\n" + table(ss, ["方法"] + VARS))
    md.append("\n## 消融对比：RMSE 相对变化及 95% 区间\n\n负数表示前者更好。区间来自按时间分块自助抽样，不包含训练随机种子的波动。")
    for reg, pairs in r["significance"].items():
        rows = []
        for name, v in pairs.items():
            x, y = name.split(" vs ")
            rows.append([f"{NAMES[x]} 对比 {NAMES[y]}"] + [
                f"{100*c:+.1f}% [{100*lo:+.1f}, {100*hi:+.1f}]"
                for c, lo, hi in zip(v["change"], v["low"], v["high"])])
        md.append(f"\n### {REGIONS[reg]}\n\n" + table(rows, ["对比"] + VARS))
    d = json.load(open(f"{a.results}/dressing.json"))
    md.append("\n## CRPS 集合对比“单值网络 + 高斯误差”基线\n\n标准差只用 2019 验证年估计：东亚逐格点，新区域每个变量一个全局值。负数表示 CRPS 训练的集合更好。")
    for reg, models in d.items():
        rows = []
        for det, v in models.items():
            ens = r["regions"][reg][v["ensemble"]]["crps"]
            rows.append([f"{NAMES[det]} + 高斯"] + [f"{x:.3f}" for x in v["gaussian_crps"]])
            rows.append([NAMES[v["ensemble"]]] + [f"{e:.3f} ({100*(e/g-1):+.1f}%)" for e, g in zip(ens, v["gaussian_crps"])])
        md.append(f"\n### {REGIONS[reg]}\n\n" + table(rows, ["方法"] + VARS))
    open(f"{a.results}/RESULTS.md", "w").write("\n".join(md) + "\n")


if __name__ == "__main__":
    main()
