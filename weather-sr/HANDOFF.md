# 交接（给下一轮对话）

先读本文件，再读 `PREREGISTRATION.md` 和 `results/RESULTS_ASSIM.md`。

## 当前状态
- 第一至三轮：ERA5 降尺度、WeatherNext 2 校准、站点查询头 OCEQ（`results/station_*.json`）。
- 第四轮（本轮）：DA-OCEQ（`wsr/st_assim.py`）。五条预注册假设只有 H1 成立。
  - 同化层单独使用输给上一轮写好但没跑的稀疏增广（`oceq_aug`）。
  - 增广在南半球、北美、东亚上好于静态头，欧洲只略好（部分时效区间跨 0），南亚约为 0，热带美洲略差。
  - 混合头增益只有 0.1–0.5%，热带美洲反而差。
- 权重：`weights/assim/`、`weights/hybrid/`。看板：`dashboard-assim/`。

## 所有区域都已“看过”
namerica、eastasia、europe、southern、sasia、tropam 现在都是开发区域。新设计要确认，需要新的划分：
最干净的是**换时间**（2020 年等其他年份的 METAR + 同期公开预报），其次是还没留出过的非洲、北亚。

## 下一步（按价值排序，均未做）
1. 归因热带美洲/南亚：附近本来就没有观测（中位距离 900–1400 km），观测头还能从哪里得到信息？
   先看 `by_distance_km`，不要先改网络。
2. 检验现实的稀疏情形：按比例随机抽稀台站（而不是整块挖掉区域），这更接近实际部署。
3. 补充输入：卫星亮温是 WeatherNext 3 的核心输入，本项目完全没有。可从公开的 Himawari/GOES 存档取样。
4. 多模型集合（FGN + IFS ENS + GenCast）作为底座，这可能比继续改解码头收益大。
5. 露点与 10 米风；目前只评 2 米气温。

## 不要重复犯的错
- 不要声称超过 WeatherNext 3。没有任何直接比较；它的预报数据需要申请访问。
- 不要把看过测试结果后的设计当作确认实验；先写预注册、先推送、再运行。
- 复杂结构未必赢：先跑最简单的对照（这次是稀疏增广）。
- FGN 取成员子集要跨 4 个训练种子。
- 同一仓库可能有别的会话在推送（本轮是 `research/`）：先 fetch，再 rebase，绝不强推。
- 推送令牌由用户在对话里给出，不写进任何文件或提交。

## 环境
- 沙箱：4 核、4 GB、无 GPU。`pip install --break-system-packages numpy numcodecs requests pyarrow typing_extensions`，
  torch 用 `--index-url https://download.pytorch.org/whl/cpu`。
- 第四轮全部训练约 40 分钟（3 个进程并行，每个 `THREADS=1`）。`stations.npz` 下载约 12 分钟。
- `dashboard/`（第二轮旧看板）的 `src/data/` 缺 `advanced.json`、`fgn_t0.json`、`fgn_era5.json`（它们在 `results/` 里，没复制过去；`public/fgn/` 也没入库），
  直接构建会失败；本轮另建 `dashboard-assim/`。
- README 第二轮指向的 `results/RESULTS_ROUND2.md` 同样没有入库（原始数字在 `results/fgn_*.json`、`advanced.json`）。
- 随机留出站上，带本站历史观测的 `oceq_own` 仍是最好的头（合并 CRPS 0.907，静态头 1.069）；`da_own` 落后于它。

## gentai 远程机器（只用于验证和推理）
- 说明在仓库 `mumu123-Del/gentai-remote-config`。走 ZeroTier 网络 `8d1c312afac9fa78`，再用受限密钥 SSH。
- **本轮没有连上**：沙箱装了 ZeroTier，能经 TCP 中继上线并发出入网请求，但一直拿不到网络配置，
  22 端口不可达。最可能是新节点没有在 ZeroTier Central 授权（本轮节点 ID `b7a4b1ae10`）。
  沙箱每轮重置，节点 ID 会变，下一轮需要用户授权新节点。
- 连上后执行：`bash remote/verify_on_gentai.sh /tmp/st/stations.npz <私钥路径>`。只做推理复核。
  该脚本的远程部分**从未实际运行过**；`wsr.verify_assim` 本身已在沙箱跑通（`results/local_verify.log`）。

## 安全（请转告用户）
`gentai-remote-config` 现在是公开仓库，其中含无口令的 SSH 私钥、内网地址和 ZeroTier 网络 ID。
建议改回私有并更换这把密钥。对话里给出的 GitHub 令牌用完后也应吊销。
