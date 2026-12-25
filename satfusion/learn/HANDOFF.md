# 交接（给下一轮对话）：几何监督三维云网络

先读本文件，再读 `PREREGISTRATION.md`、`README.md`（结果）。上层 `satfusion/HANDOFF.md` 是上一轮的。

## 下一步（按价值排序，均未做）
1. 标签偏差：立体晴空零点偏高 1.3–2.0 km（上一轮 H1 未过）。先查两星扫描时间差与配准，修正后重训。
2. 独立真值换成主动遥感（EarthCARE）；VIIRS 与 ACHA 同属红外反演，不是雷达/激光。
3. 补齐其他季节（现在只有 10–12 月），换新时次重新预注册。
4. FY-4B：需要用户提供 NSMC 的 AGRI L1 文件（读取器 `satfusion_pipeline/fy4b.py` 只用合成文件测过）。
5. 模型训练到约 3500 步就因内存停止（计划 7000 步），有 GPU 时应训完并加大网络。
6. Sentinel/Landsat 进模型（例如云影几何作为高分辨率独立高度检验），现在只做静态叠加。

## 复现
```bash
cd satfusion && export PYTHONPATH=.
python -m learn.data train 0 1 && python -m learn.data val 0 1 && python -m learn.data test 0 1
python -m learn.model patches && python -m learn.model train M 0 7000   # M 1、M 2、M1 0、PIX 0 同理
python -m learn.evaluate pacific && python -m learn.evaluate viirs-fetch && python -m learn.evaluate viirs
python -m learn.evolve cloud && python -m learn.evolve aerosol
python -m learn.export web/public/data/learn
python -m learn.verify 4        # 只推理复核
```
数据缓存在 `/tmp/sfdata`，不入库，可由公开数据重建。

## 沙箱的坑（本轮实际踩到）
- 4 核 / 3.9 GB 无交换区：5 个训练进程各约 650 MB，加上其他任务使沙箱失去响应约 30 分钟。训练最多并行 3 个。
- CPU 卷积库按张量形状缓存，窗口大小不一的推理会涨到 3.5 GB 被杀；现在固定块形状。
- `pkill -f` 会匹配当前 shell（含 heredoc 里的文字）；用 `learn[.]` 写法并放进单独脚本。
- 后台任务用 `setsid nohup ... < /dev/null &`，否则命令超时会把它一起杀掉。
- 同一仓库有其他会话在推送：先 fetch 再 rebase，绝不强推；新克隆要先设 `user.name/email`。

## gentai（只用于验证和推理）
- 本轮**没有连接、没有使用**。`gentai-remote-config`（目前是私有仓库）写明临时密钥 gentai-calc 已于 2026-12-26 作废删除，
  当前文件里只有公钥和 SSH 配置。没有从 git 历史里取回作废密钥。
- 用户可在自己已入网的电脑上执行 `bash satfusion/remote/verify_learn_on_gentai.sh gentai`（脚本从未在 gentai 上运行过）。

## 安全
- 对话里给出的 GitHub 令牌应尽快吊销或更换；它没有写入任何文件或提交。
- 任何私钥都不要放进仓库（即使是私有仓库）。
