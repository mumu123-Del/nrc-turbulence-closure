# satfusion：多星三维大气重构

双静止卫星立体测云高（Himawari-9 × GOES-18）、多源波段叠加、极轨卫星动画、分层细粒子气溶胶三维显示。

## 目录
| 路径 | 内容 |
|---|---|
| `satfusion_pipeline/` | 数据读取、立体匹配、光流外推、GEFS 气溶胶、导出、复核、FY-4B 转换 |
| `web/` | Next.js + PostgreSQL 网页端（`npm ci && npm run build`，需 `DATABASE_URL`） |
| `PREREGISTRATION.md` | 假设与阈值（先提交后运行） |
| `satfusion_results/` | 全部结果、运行日志 |
| `remote/verify_on_gentai.sh` | gentai 上只做推理复核 |

## 结果（6 个测试时次，参数只在另一个开发时次上调过）
| 假设 | 结果 |
|---|---|
| H1 晴空高度中位绝对值 ≤ 1 km | **不成立** 0/6（1.28–2.02 km） |
| H2 对 GOES-18 ACHA 云顶高度中位差 ≤ 1.5 km | 成立 6/6（0.73–1.24 km，相关 0.73–0.88） |
| H3 优于单通道亮温直减率法 | 成立 6/6（亮温法 1.48–3.28 km） |
| H4 光流外推 +30/+60 min 胜持续性 | 成立 6/6（经典方法，不是新意） |
| H5 CAMS 气溶胶平流 | **未完成**（Open-Meteo 当日额度用尽） |
| H6 GEFS-Aerosols 平流 12 h | 成立 9/12，**刚好压线**；真值是同一模式的分析场 |

## 边界
- **没有证明也不声称优于 WeatherNext 3。** 它是全球 15 天集合预报；本项目是区域观测重构，没有可比指标。
- ACHA 本身是红外反演，不是雷达/激光真值。
- 立体高度只在两星重叠区可用（约日界线附近），东亚没有这个能力。
- 立体匹配未通过的云像元用同场实测标定的“亮温→高度”表补齐，界面上标为估计。
- 气溶胶三维分布是 GEFS-Aerosols 模式产品，不是卫星反演；层高按标准大气近似。
- 静止卫星立体测高是已有技术。
- FY-4B 读取器只用合成文件做过几何检查，没有读过真实文件。

## 复现
```bash
pip install -r requirements.txt
export PYTHONPATH=.
python tests/test_fy4b.py
python -m satfusion_pipeline.evaluate dev
python -m satfusion_pipeline.evaluate test      # 约 6 分钟（4 核，下载约 1–2 GB）
python -m satfusion_pipeline.gefs               # H6
python -m satfusion_pipeline.verify             # 只推理，与入库结果比对
python -m satfusion_pipeline.export clouds  web/public/data
python -m satfusion_pipeline.export aerosol web/public/data
python -m satfusion_pipeline.export results web/public/data
```
注：导出和测试用到的时次写死在代码里。NOAA 桶长期保留；GEFS 与 GIBS 的“最新”数据有保留期。
