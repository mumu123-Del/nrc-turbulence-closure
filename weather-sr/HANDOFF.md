# 交接（给下一轮对话）

## 当前状态
- 第一轮：ERA5 降尺度，7 个模型，见 `results/RESULTS.md`。
- 第二轮：在 WeatherNext 2（FGN）2022 真实预报上做校准与链条实验，见 `results/RESULTS_ROUND2.md`。
- 网页看板：仓库里在 `dashboard/`，沙箱里就是项目根目录。

## 目录
`wsr/` 框架；`weights/` 全部权重（含 `neural_*_{t0,era5}.pt`、`pixel_*.npz`、`fgn_style.pt`）；
`results/` 指标；`dashboard/` 网页；`run_experiments.sh`（第一轮）、`run_round2.sh`（第二轮，可断点续训）。
`sync_from_app.sh <仓库路径>` 把沙箱项目同步回仓库。原始数据不入库：
`python -m wsr.data`（ERA5，约 2 分钟）、`python -m wsr.fgn`（FGN + 真值，约 7 分钟，落盘约 6 GB）。

## 沙箱环境
`pip install --break-system-packages torch --index-url https://download.pytorch.org/whl/cpu`
（先装 numpy numcodecs requests matplotlib typing_extensions）。没有 venv 模块。4 核、4 GB、无 GPU。

## 不要重复犯的错
- 不要声称超过 WeatherNext 3。没有任何直接比较。
- FGN 成员按 4 个种子 × 16 排列；取子集必须跨种子（`fgn.MEMBER_IDS`），否则基线不公平。
- 以 HRES 分析场评判 FGN；用 ERA5 评判会把分析场差异算成“提升”。
- 集合 CRPS 要和“单值 + 误差分布”或强后处理基线比。
- “网格纹来自逐块常数投影”已被证伪（SEC 实验），不要再沿这条路走。
- `pkill -f` 的模式会匹配到当前 shell，用 `wsr[.]chain` 这种写法。
- 远端 folk 分支有别人在同时提交：先 `git fetch` 再 rebase，绝不强推。
- 推送密钥由用户在对话中临时提供，绝不能写进任何文件或提交。

## 下一步（按价值排序，均未做）
1. 校准：用满 64 个成员、更长的训练期（GenCast 2020、Aurora 2022 也在 WeatherBench2 上，可做多模型组合）。
2. 多模型超级集合：FGN + IFS ENS + GenCast 的加权组合，这是最可能超过单一模型的框架级办法。
3. 站点真值：WeatherBench2 有 `datasets/metar/`。WeatherNext 3 的强项在站点，这才是有意义的对照口径。
4. 链条：用 HRES 分析场（而非 ERA5）微调降尺度器，再看粗核心链条的差距能缩小多少。
5. 查明校准后集合按 RMSE 偏宽的原因（按格点分解离散/误差比）。
6. 需要 GPU：训练自己的自回归预报核心。当前沙箱做不到。
