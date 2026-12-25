# weather-sr：守恒地形响应集合降尺度（NCTE）

把 1.5° 气象场超分辨率到 0.25°（6 倍），变量为 2 米气温、10 米风 u/v、海平面气压。
全部用公开的真实 ERA5 资料训练和检验，纯 CPU 即可复现。

## 第四轮：站点解码头里的资料同化（DA-OCEQ）

完整数字见 [results/RESULTS_ASSIM.md](results/RESULTS_ASSIM.md)，判定标准见 [PREREGISTRATION.md](PREREGISTRATION.md)
（两次预注册都在对应运行之前提交推送）。只评 2 米气温，底层预报是 WeatherNext 2 的 2022 年回报。
**没有与 WeatherNext 3 比较过，没有证明超过它。**

| 预注册假设 | 结果 |
|---|---|
| H1 同化头在确认区域上不比静态头差 | 成立（8/8） |
| H2 同化头在随机留出站上不比注意力头差超过 1% | **不成立**（差 2.3–4.1%） |
| H3 同化头优于稀疏增广注意力头 | **不成立** |
| H4 混合头优于稀疏增广头 | **不成立**（全球、南亚略好，热带美洲差） |
| H5 稀疏增广头在新区域上优于静态头 | **不成立**（南亚约为 0，热带美洲略负） |

目前推荐的默认头是 `oceq_aug`（注意力 + 稀疏增广）：结构最简单，有近邻站时明显有益；
整片无站区域里它与静态头相差很小，正负取决于区域。`da_own`/`oceq_own` 对比中同化头同样落后。

复现：

```bash
python -m wsr.st_data --out /tmp/st                  # 下载约 1.3 GB METAR 和数十 GB 预报分块
python -m wsr.st_assim --data /tmp/st/stations.npz   # 第一批：5 个划分
python -m wsr.st_assim --data /tmp/st/stations.npz --splits sasia,tropam,main \
    --variants geo,oceq_aug,hybrid --prefix hybrid --weights weights/hybrid
python -m wsr.report_assim
python -m wsr.verify_assim --data /tmp/st/stations.npz   # 只做推理，复核入库权重
```

看板在 `dashboard-assim/`（在线推理：可屏蔽邻站观察退化行为）。

## 第二轮：建在 WeatherNext 2 真实预报之上

数字见 [results/RESULTS_ROUND2.md](results/RESULTS_ROUND2.md)。公开数据只有 WeatherNext 2（FGN）的 2022 年预报，
**没有和 WeatherNext 3 的任何比较，也没有超过它的证据**。

| 实验 | 结果 | 代码 |
|---|---|---|
| 在 WeatherNext 2 预报上做逐成员校准 | 对 HRES 分析场 CRPS 降低约 2–4%（2022 年 9–12 月，严格时间外推） | `wsr/calibrate.py` |
| 神经校准 对比 逐格点校准 | 各有胜负；两者混合最稳，相对逐格点只多约 0–1% | 同上 |
| 1.5° 成员 + 守恒降尺度 代替原生 0.25° | 对 HRES 分析场差约 2–29%，**不划算** | `wsr/chain.py` |
| 本框架降尺度 对比 同规模 FGN 配方 | 见结果表；CRPS 更低且守恒 | `wsr/advanced.py` |
| SEC 平滑精确守恒投影 | **负结果**：CRPS 不变，网格纹没有减轻 | `wsr/ops.py: project_smooth` |

需要注意：

- 校准是成熟的后处理技术（EMOS、逐成员校准），不是本项目首创。
- 真值换成 ERA5 时气温提升大得多，主要是在纠正两套分析场的差异，应以 HRES 结果为准。
- 校准后的集合按 RMSE 标准偏宽（离散/误差比大于 1），但公平 CRPS 更低。原因没有查明。
- FGN 的 64 个成员是 4 个种子 × 16 个。只取前 8 个等于单种子，会高估提升
  （见 `results/fgn_t0_single_seed.json`）；正式结果每个种子取 2 个。
- 测试期只有秋冬 4 个月；验证期只有 8 月下旬 12 天。

复现：`bash run_round2.sh`（需要 `weights/plain.pt` 等第一轮权重）。
对任意 2022 年起报时次做校准：`python -m wsr.forecast run --date 2022-11-03T00 --lead 72 --region europe`。

# 第一轮

## 先说清楚它不是什么

- 它**不是**天气预报模型。输入是把 ERA5 真值做面积平均得到的粗场（perfect-prognosis 设定）。
  接到真实预报模式的 1.5° 输出上时，误差会叠加模式自身的偏差，这一点没有测过。
- 它**没有**和 WeatherNext 3 比较过，不能声称超过它。WeatherNext 3 是用卫星与站点观测训练、
  做 15 天集合预报的全球模型，任务和规模都不同。
- 网络很小（约 30 万参数）、区域训练、4 个变量、没有降水。

## 方法

| 部件 | 做什么 | 代码 |
|---|---|---|
| 守恒投影 | 先用平滑的双三次修正，最后做一次块常数修正，使每个成员的粗网格均值严格等于输入 | `wsr/ops.py: project` |
| 解析先验 | 每个格点一个闭式岭回归（12 个预报因子），网络只学它的残差；只适用于有训练资料的区域 | `fit_pixel_regression` |
| 地形响应头 | 网络在粗一级网格上预测随环流变化的系数，乘以高分辨率的次网格地形、海陆、坡度和爬坡风 | `wsr/model.py` |
| 概率集合 | 空间噪声 + 全局 FiLM 噪声，用双成员公平 CRPS（逐点 + 3×3 邻域）训练 | `wsr/train.py: loss_fn` |

相关的已有工作：硬约束降尺度层（Harder 等, 2023）、函数空间噪声与 CRPS 训练
（Alet 等, 2025, FGN，即 WeatherNext 2 的方法）、AIFS-CRPS（Lang 等, 2024）。
守恒约束和 CRPS 集合都不是本项目首创。本项目的内容是这些部件与解析先验、地形响应头的组合，
以及逐项消融；没有做过系统的文献检索，**不主张任何部件的首创性**。

## 复现

```bash
cd weather-sr
pip install -r requirements.txt
python -m wsr.data --out /tmp/wsr-data          # 下载真实 ERA5，约 2 分钟（流量约 10 GB）
python -m unittest discover -s tests
DATA=/tmp/wsr-data bash run_experiments.sh      # 7 个模型，4 核约 1 小时
python -m wsr.evaluate --data /tmp/wsr-data --runs runs --out results
python -m wsr.report --results results
```

数据划分：训练 2015–2018（东亚，835 时次），验证 2019（98），测试 2020–2021
（225 时次 × 东亚、欧洲、北美）。欧洲和北美完全不参与训练和归一化。

## 用发布的权重推理

```bash
python -m wsr.infer --date 2021-07-20T00 --region europe \
    --weights weights/ensemble_transfer.pt --members 8 --png case.png
python -m wsr.infer --region eastasia --weights weights/ensemble.pt \
    --prior weights/prior_eastasia.npz
```

`weights/*.pt` 内含网络参数、结构配置和归一化统计量。`wsr.train` 会定期写 `runs/<名称>/resume.pt`，
重新执行同一命令即从断点继续。

## 结果摘要（2020–2021 独立测试）

完整表格见 [results/RESULTS.md](results/RESULTS.md)。下面的百分比是 RMSE 或 CRPS 的相对变化，范围覆盖 4 个变量。

- **守恒投影**：在三个区域、全部变量上都有改进，比普通残差 CNN 低 1.9%–6.2%；守恒误差从 K / m·s⁻¹ 量级降到舍入误差量级。
- **解析先验**（仅训练区域）：收益最大，低 3.7%–7.8%。完整网络比逐格点线性回归低 6%–18%。
- **地形响应头**：收益小且不一致。在新区域低 0.2%–3.9%（欧洲 V10 的区间跨 0）；东亚无先验时风场反而略差 0.2%；有先验时只低 0.3%–1.1%。
- **CRPS 集合**：单个成员的小尺度功率为 ERA5 的 0.78–1.03 倍（单值网络 0.48–0.86）。
  CRPS 在训练区域只比“单值网络 + 高斯误差”好 0.3%–4.4%，新区域好 4.5%–26%（那里的基线只能用全局标准差）。
  离散度偏小（离散/误差比 0.73–0.92）。集合均值 RMSE 在气温和风上比单值网络差 2%–5%。

![欧洲样例（该区域从未参与训练）](results/case_europe_20210720.png)

## 局限

- 每个变体只训练一个种子，置信区间只反映测试时次抽样。
- 集合离散度带有 1.5° 间隔的网格纹，来自逐块守恒约束。
- 测试集用于全部消融对比；超参数没有在其上调整，但也没有另外保留的最终盲测集。
- 守恒指的是纬度加权的块平均与输入一致，不是动力学意义上的质量或能量守恒。

## 网页看板

`dashboard/` 是 Next.js + PostgreSQL 应用：成绩表、消融区间和超分辨率场对比。

运行看板：在 `dashboard/` 里设置 `DATABASE_URL`，然后 `npm ci && npx drizzle-kit push && npm run build && npm start`
（`drizzle.config.json` 默认指向本机 PostgreSQL）。
