# 交接说明：下一轮从哪里接着做

这份文档写给**下一轮会话**（或任何人）。仓库本身就是硬盘：所有代码、数据、结果和文档都已提交，克隆后即可继续，不需要任何沙箱内的临时文件。

```sh
git clone https://github.com/mumu123-Del/nrc-turbulence-closure.git
cd nrc-turbulence-closure && npm ci && npm test
```

默认分支是 `folk`（建仓时生成的名字，不是 `main`）。

## 当前状态（截至本文提交时）

| 部分 | 状态 |
|---|---|
| 二维 NRC 闭合 | 已检验，42 个检验初值全部优于 Jansen–Held，参数冻结 |
| AFSC 的四项不足 | 已补做，见 `docs/afsc.md`；结论对原方法部分不利 |
| 三维（壁面、地形、Taylor–Green） | 已检验，见 `docs/three-d-terrain.md`；闭合没有降低流场误差 |
| 速度定律的三维检验 | **未判定**，见 `docs/kovasznay-3d.md`；缺 128³ 强迫运行 |
| 能量归还项的因子实验与预报消融 | 已完成，见 `docs/return-energy.md`；猜想被否证，附带一个未解释的改进 |
| 精确整数证书、维度提升 | 已完成，见 `docs/certificates.md` |
| 自洽吸收层理论 | **已推导并被自己的数据否证**，见 `docs/absorbing-layer.md` |
| 四维闭合检验 | **不可能在当前算力下完成**，见下 |

`npm test` 目前跑四组验证（二维回归、三维恒等式、任意维恒等式、精确算术证书），约 15 秒。CI 在每次推送时运行它加 typecheck、lint、build 和一条用入库数据评分的命令。

## 待办，按价值排序

### 1. 三维强迫湍流中的 Λ（最有价值；**实测成本约 4 小时，不是 1.5 小时**）

**本轮实测的成本**（`node --import tsx` 直接计时，128³、K = 42、d = 3）：**12.0 s/step**，`dt ≈ 0.0152`（cfl 1.6，u = 2.5），即约 **100 步、20 分钟一个时间单位**。12 个时间单位 ≈ 4 小时。上一轮写的"60–90 分钟"是错的，别按那个估。

要在这一轮做完只剩两条路：把 `SolverNd.tendency` 的 FFT 换成专用的三维路径（`src/lib/turbulence/fft3.ts` 的 `Grid3` 每步快约 2–3 倍），或把目标降到 64³ 并换强迫。64³ 是 0.82 s/step、约 27 s 一个时间单位，代价可忽略，但 Kη ≈ 1.3，没有惯性区——`docs/kovasznay-3d.md` 已经说明 64³ 判定不了。

低成本替代（本轮新加的）：在 64³ **受迫**湍流里测层内速度剖面（`npm run return-energy -- cross`，约 8 分钟），它不需要惯性区，已经改进了对"符号跟维度走"的理解。



`docs/kovasznay-3d.md` 的检验没有判定：64³ 没有惯性区。需要 128³、ν = 0.006、Kη ≈ 1.4。

```sh
npm run kovasznay -- 128 0.006 12     # 估计 60–90 分钟，输出 JSON 到 stdout
```

注意：这个命令在 4 核机器上跑了 25 分钟还没到第一个报告点（t = 10）。**先把 `scripts/kovasznay-3d.ts` 里的报告间隔改小**（现在是每 5 个时间单位一行），否则看不到进度。判定标准：若存在一段 Π(k) 近似恒定（变化 < 20%）且 Λ 落在 0.4–0.6，则速度定律在三维发展充分的湍流中成立；若 Λ 明显低于 0.4（64³ 给的是 0.2–0.4），则 κ 不是维度无关的常数，`docs/scale-space-transmission.md` 的核心假说需要修改。

同时应换一种强迫：现在用的是"把 |k| ≤ 2.5 的模态能量重置为常数"，它会干扰能量输运。更干净的是随机相位的窄环强迫（AFSC 原文用的那种）。

### 2. 二维与三维吸收层的偏差方向相反，原因**仍然未知**

此前标为“已回答”，是错的：用实测 s = Π/I 解释衰减是循环论证（收支恒等式，见 `docs/absorbing-layer.md` 与 `scripts/flux-budget.ts`）。任何新解释都必须从阻尼率和谱本身预言出 Π(k)，不能用实测通量反推速度。参考量应当用滤波 DNS 通量，这一步已做（`scripts/resolved-flux.ts`）：LES 在 0.76K 以内与之相差不超过 7%，顶端明显偏低，即相对真值是**阻尼过强**。三维的同类比较还没做，需要三维 DNS 的瞬时场。

同一轮里，对“速度剖面为何随维度不同”做的排除实验（`docs/return-energy.md`；速度剖面仍是一个可测的事实，但它不是偏差符号的解释）：

- **能量归还项**：2×2 因子实验（归还开/关 × 二维/三维），开关对调后剖面逐点不变（0.90K 处 1.63 对 1.64；0.67 对 0.67）。
- **受迫还是衰减**：二维衰减照样上升（2.25），三维受迫照样下降（0.79）。
- **能量水平或高波数能量**：关掉归还项后两者都离 DNS 更远，误差却更小。
- **速度指数 γ**（部分）：换算到同一指数下，二维 1.27、三维 0.87，缩小了差距但没有消掉符号。

**另一个未解释的发现（值得追）**：在二维基准的 42 个样本上，**关掉能量归还项让预报在 38 个样本上变好**（误差 25.758% → 25.286%，配对 t = −6.46），相关系数也略升（0.9634 → 0.9644）；但能量偏差（+0.13% → −0.93%）和高波数能量（0.902 → 0.848）都更差。机制未明。代码里默认仍为“开”（保持历史结果可比）。`npm run return-energy -- forecast` 约 1 分钟。


### 3. ~~把设计透过率做准，是否让预报更准？~~（已回答：不会）

`docs/absorbing-layer.md` 的"设计反射率 R 是杠杆吗"一节已用数据回答：把 ln(1/R) 从 2 扫到 12，大尺度强迫与小尺度强迫的误差极小值都落在 3–6 之间，与出厂值 4 相差不超过 1%；推到 12（足以补偿实测的 8 倍吸收不足）反而恶化 5.6%–11.7%。结论是 **R 是稳定性参数，不是精度目标**。数据在 `results/sensitivity-attenuation.json`。

（早先这里写的“实测透过率是设计值的 8 倍”是错的：同一波数上是线性预言的约 2 倍。）

### 4. ~~LES 的全局谱偏置约 15%~~（已回答：随分辨率收敛）

见 `docs/spectral-bias.md`。同一时刻对比下偏差仍在，但 K = 42 → 127 单调收敛（0.88 → 0.98），不由吸收层强度决定。未直接验证"缺少三波相互作用"这一机制。

### 5. 四维：当前算力下不可能（不要尝试）

32⁴ 参考解的 Reynolds 数只有约 10，Kη = 1.3，没有惯性区；16⁴ 粗网格上闭合比不加闭合更差。要得到有意义的四维结论需要 64⁴（约 1700 万格点）。`SolverNd` 在 16⁴、K = 5 时每步约 5 秒，64⁴ 会慢 4096 倍。**除非有几百核小时，否则不要碰。** `docs/certificates.md` 里的精确证书是目前唯一对 d ≥ 5 有意义的结果。

### 6. 与另一组实验对齐

`docs/afsc-sweep.md`、`docs/threed-validation.md`、`docs/higher-dimensions.md`、`docs/subgrid-3d.md` 是**另一次会话**独立写的（另一套求解器 `src/lib/nd/`、`src/lib/threed/`，另一套脚本）。两组结果在能互相比较的地方一致（512² 谱斜率 −3.69 对 −3.71；32³ Taylor–Green 拟能峰值都是 4.19），交叉对照见 `docs/scale-space-transmission.md`。

对方最近还加了"不变量格"工作（`src/lib/turbulence/invariants.ts`、`scripts/invariants.ts`、`results/invariants/`），精确判定 Galerkin 截断在 d = 2–6 下逐模态的二次不变量，与 `docs/certificates.md` 互补。接手前先读它的文档，避免重复。

已知矛盾：`docs/threed-validation.md` 的结论部分仍写着二维 Taylor–Green 涡"含完整非线性项"，而 `docs/higher-dimensions.md` 已更正（该涡投影后非线性项为零）。**以更正为准。** 下一轮若整理文档，应当修掉这一句。

## 文档生成脚本

`docs/absorbing-layer.md` 由 `scripts/doc-absorbing-layer.py` 从 `results/absorbing-layer.json` 与 `results/sensitivity-attenuation.json` 生成，改数据后重跑即可，文中数字带断言校验。

**其余文档的生成脚本已随沙箱重置丢失**（它们当时放在沙箱的临时目录，没有入库）。`docs/turbulence.md`、`docs/afsc.md`、`docs/certificates.md`、`docs/three-d-terrain.md`、`docs/scale-space-transmission.md` 现在只能手工编辑；它们的原始数据都还在 `results/` 与 `data/`，需要时可以重写生成脚本。这是上一轮的一个疏忽，别再犯：**任何生成文档的脚本都要入库。**

## 已知的坑（都踩过）

- **沙箱会在轮次之间重置，`/tmp` 会丢。** 上一轮 90 MB 的 DNS 数据因此丢失，重算花了 34 分钟。所以：任何要保留的数据必须写进仓库（`data/`、`results/`），不要留在 `/tmp`。已入库的二维 DNS（54 MB）和三维参考解（24 MB）不会丢。
- **不要用 `pkill -f <模式>` 杀后台任务**，模式会匹配到正在执行的那条 shell 命令本身，把自己的会话杀掉。用 `pgrep -x node` 再逐个检查 `/proc/<pid>/cmdline`。
- **同一个端口不要复用**：`next start -p 3100` 被杀后立刻重启会因端口占用而起不来，页面看起来"卡住"。换端口或先确认端口空闲。
- **`node_modules` 不要用符号链接**：Turbopack 不解析项目根之外的包，`npm run build` 会报 `Could not find the Next.js package`。用真实安装。
- **另一会话可能同时在推送。** 推送前先 `git fetch` 并检查 `git log HEAD..origin/folk`；有就 `merge`，**绝不 force push**。`package.json` 是最常见的冲突点。
- **令牌只在 git 命令的临时 credential helper 里用**，不要写进 `.git/config`、文件或提交信息。每轮结束后请用户吊销。

## 仓库结构

| 路径 | 内容 |
|---|---|
| `src/lib/turbulence/` | 二维、三维、任意维谱求解器；NRC、AFSC-F、自洽吸收层检验用的闭合；精确证书引擎 |
| `src/lib/nd/`、`src/lib/threed/` | 另一组会话的求解器（保留，用于交叉对照） |
| `src/modules/turbulence/` | 浏览器实验室（`npm run dev` 后打开首页） |
| `scripts/` | 各研究的可复现入口，见 `package.json` 的 scripts |
| `data/dns/`、`data/3d/`、`data/4d/` | 直接数值模拟与参考解 |
| `results/` | 所有研究的原始 JSON，文档里的每个数字都出自这里 |
| `docs/` | 各研究的推导、结果、限制 |
| `scripts/doc-absorbing-layer.py` | 由 `results/` 重新生成 `docs/absorbing-layer.md` |

## 写文档的约定（请沿用）

- **数字不手抄。** 文档由脚本从 `results/*.json` 生成或用断言校验；改数据后必须重跑生成脚本。
- **负面结果照写。** 本仓库里被否证的假说（自洽吸收层、"峰值提前源于通量估计偏高"、"分数阶 α"）都保留全文和判定数据。
- **明确区分**：截断系统的结论 vs 方程本身的结论；设计值 vs 实测值；单次实现 vs 系综。
- 每份文档都要有"限制"和"这不能证明什么"。
