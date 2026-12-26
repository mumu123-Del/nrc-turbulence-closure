# 交接说明：下一轮从哪里接着做

> **气象部分最新一轮（OMNI-2，对比 WeatherNext 3）**：先读 [`omnisat/HANDOFF.md`](../omnisat/HANDOFF.md)。

> **最近一轮做的是天气部分**：请先读 [`weather-sr/HANDOFF.md`](../weather-sr/HANDOFF.md)（站点解码头的资料同化，结果与 gentai 连接状态）。
> 本文以下内容是湍流闭合研究的交接。

这份文档写给**下一轮会话**（或任何人）。仓库本身就是硬盘：所有代码、数据、结果和文档都已提交，克隆后即可继续，不需要任何沙箱内的临时文件。

```sh
git clone https://github.com/mumu123-Del/nrc-turbulence-closure.git
cd nrc-turbulence-closure && npm ci && npm test
```

默认分支是 `folk`（建仓时生成的名字，不是 `main`）。

## 最新一轮：连续振幅区间证书

请先读 [`research/continuum/HANDOFF.md`](../research/continuum/HANDOFF.md)。下一节是再上一轮的逐点证书。

## 逐点证书（上一轮）

代码 `research/`，文档 `docs/regularity-certificate.md`（由 `research/report.py` 从 `research/doc.template.md` 生成，**改模板不要改生成结果**）。重跑：`bash research/run.sh`（4 核约 15–20 分钟，单个 g++ 编译，无依赖）。

已完成：tg A = 3…13、无对称性随机初值 A = 6/9 共 12 个证书；A = 30 失败对照；独立 JS 实现复核 A = 3、5、6；`--selftest` 校验 2×2 范数公式。

待办，按价值：(1) 用区间算术或第二套实现复核 A ≥ 8（Python/Rust/MPFR 均可，不要照抄 certify.cpp）；(2) 舍入界改用实测 max|U| 与 ℓ² 范数，让 N = 31 可用，再试 A = 15+；(3) 加权范数降低 Λ；(4) 请懂 PDE 的人审证明；做完整文献检索（至少 arXiv:1402.0487、arXiv:2609.16157）再谈任何“超过已有阈值”。

独立 JS 复核器试过 A = 8（N = 9，h = 0.004），25 分钟内未跑完，**未定**；需要编译语言重写才现实。展示页源码快照在 `research/webapp-snapshot.tar.gz`（需要 PostgreSQL + Drizzle，与本仓库应用分开）。

坑：`pkill -f` 会匹配到自己的 shell；舍入界是先验分析而非区间算术，文档里不要写成“严格区间验证”。

## 当前状态（截至本文提交时）

| 部分 | 状态 |
|---|---|
| 二维 NRC 闭合 | 已检验，42 个检验初值全部优于 Jansen–Held，参数冻结 |
| AFSC 的四项不足 | 已补做，见 `docs/afsc.md`；结论对原方法部分不利 |
| 三维（壁面、地形、Taylor–Green） | 已检验，见 `docs/three-d-terrain.md`；闭合没有降低流场误差 |
| 速度定律的三维检验 | **未判定**，见 `docs/kovasznay-3d.md`。已有 128³ 强迫运行的可续跑检查点（`data/forced3d/n128`，t = 24、4 个样本、Λ ≈ 0.2–0.3），但还没有惯性区；64³ 的黏性扫描也没有 |
| 能量归还项的因子实验与预报消融 | 已完成，见 `docs/return-energy.md`；猜想被否证，附带一个未解释的改进 |
| 精确整数证书、维度提升 | 已完成，见 `docs/certificates.md` |
| 自洽吸收层理论 | **已推导并被自己的数据否证**，见 `docs/absorbing-layer.md` |
| 四维闭合检验 | **不可能在当前算力下完成**，见下 |

`npm test` 目前跑五组验证（二维回归、三维恒等式、任意维恒等式、正交无散谱基、精确算术证书），约 20 秒。CI 在每次推送时运行它加 typecheck、lint、build 和一条用入库数据评分的命令。

## 待办，按价值排序

**本轮新增（形状—强度对照，32³ 与 64³ 已完成）**：`docs/order-control.md`、`scripts/order-control.ts`、`scripts/doc-order-control.py`、`src/lib/turbulence/orderControl.ts`，数据 `results/order-control-n{32,64}.json`。固定截断处阻尼率 r(K) 后，p 仍决定阻尼向低波数延伸的宽度：p=1 抹掉可分辨段，p=2 谱过陡（64³ 斜率 −2.45），p=4 较平衡，p=8 保留顶端堆积。不存在“只改形状”的中立归一化；下一步若继续，应把顶端强度 r(K) 与宽度/曲率作为两个独立参数扫描，而不是只扫 p。

**判决性实验（本轮完成，最重要）**：`docs/oracle-drain.md`、`src/lib/turbulence/oracle.ts`、`scripts/doc-oracle.py`，数据 `results/oracle/`。让抽取在每壳层每时刻精确等于 DNS 实测次网格损失后，预报在 **12/12** 个算例上仍比默认 NRC 差（有时不如不加闭合）。**结论：匹配能量收支（分布+总量）不足以改善预报。** 因此不要再把"对上真实损失剖面/总量"当作优化目标；下一步应转向能复现动量与相位作用的模型（张量结构、随机相位），并直接以预报误差为目标。64³ `tgv` 上 oracle 能谱更准而流场更差，是这条结论的直接旁证。

**三旋钮扫描（本轮完成）**：`docs/layer-scan.md`、`src/lib/turbulence/layer2.ts`、`scripts/layer-scan.ts`、`scripts/doc-layer-scan.py`，数据 `results/layer-scan-n32.json` 与 `results/layer-scan-heldout/`。两条结论：(1) 在钉住低模态能量的强迫下，总耗散由输入决定，闭合参数只改变耗散位置（耗散变化 35%，堆积变化 105 倍）；(2) 用"低堆积+保可分辨能量+宽平台"筛出的层在 12 个独立地形检验上全部更差，**该筛选标准不可迁移**。下一步若继续，应同时匹配阻尼的径向分布**和**总量（见 `docs/radial-mismatch.md`），并直接以预报误差为目标，而不是用统计态代理指标。

**本轮新增（剖面模板 + 判决性 2×2，已完成）**：`docs/profile-template.md`、`src/lib/turbulence/template.ts`、`scripts/template-test.ts`、`scripts/oracle-smoothing.ts`、`scripts/doc-template.py`，数据 `results/template-test-n*.json`、`results/oracle-smoothing-n32.json`。

结论（回答了"按真实损失剖面成形的新层"这一遗留项）：**决定成败的是放置方式，不是强度来源。** 在留出算例 iso-2（32³）上完全交叉后：同样用真值时变总量，`drain`（r = Λ·shape/(2E_model)）给出 44.0%／谱 2.40，`rate`（r ∝ shape 再缩放）给出 38.3%／谱 0.30。上限诊断显示所有失败配置几乎每步触及速率上限 200，所有成功配置从不触限。`rate` 放置在 3 个区块共 18 个算例上能谱误差全部优于 NRC；流场误差 64³ 上 4/6 改善、32³ 上 1/6 与 0/6。

**oracle 判定已复核并被推翻（本轮）**：`docs/oracle-recheck.md`、`src/lib/turbulence/oracleStable.ts`、`scripts/doc-oracle-recheck.py`，数据 `results/oracle-recheck/`。直接施加真值阻尼率（`oracle-rate-raw`，速率有界 ≤ 9.2）在 **12/12** 个算例上优于 NRC；原文的 `1/E_model` 放置为 0/12，且 `oracle-exact` 有 26% 的壳层步"要求抽走的比拥有的还多"。**结论：匹配"抽取量"不可实现且有害；匹配"阻尼率"有效，且不要再配总量（缩放因子会发散到 3.6e5）。** 下一步应把"真值率剖面"作为目标去构造可部署闭合（它不含真值信息时如何估计 r(k)），而不是继续匹配能量收支。

**仍未做**：预报误差主要由相位/结构决定，而本文所有闭合都只动能量抽取。下一步应转向能影响相位的机制（例如随机反向散射的相位注入、或 EDQNM 的相位信息），而不是继续调节能量收支。

**下一步建议（本轮新增）**

- `docs/layer-shape.md`（已回答）：p 是唯一实际旋钮，ln(1/R) 不影响可分辨谱。开放问题：p = 4 的 "干净 −5/3" 有多少来自对可分辨尺度的额外阻尼？可用固定总抽取量（而非固定光学厚度或固定峰值率）的归一化来回答。实现时注意：不能用初始场上的总抽取量做归一化（初始场在层作用处能量为零），要用层实际作用的波段上的量。

- `docs/layer-order-3d.md`：三维闭合的层阶数 p = 8 造成能量堆积。p = 4 减轻，但同时改变了总阻尼强度，两个因素没有分开。建议固定总抽取量、只改 p，做一次干净的对照。
- `docs/subgrid-3d.md`（先验：抽取过多）与强迫 LES（后验：能量堆积）看起来相反，尚无统一解释。

- `docs/radial-mismatch.md`（本轮，**已回答两个开放问题**）：① "先验抽取过多"与"后验能量堆积"并不矛盾——NRC 把 79%–98% 的抽取放在顶端 3 个壳层，而三维真实损失有 37%–79% 发生在 0.85K 以下；把总量缩放到与真值相等后，顶端与谱误差都修好，**层下堆积纹丝不动**（1.13 → 1.12）。② 二维为何有效：二维真实的拟能损失本来就集中在顶端（份额 0.83–1.04），同一个剖面在那里是对的。新增 `scripts/radial-2d.ts`、`scripts/radial-mismatch.py`、`closure3()` 的 `nrc:<gain>`、LES 输出的 `mid` 字段。
- 由此得到的设计判据：**以"层下份额接近真值"为目标，而不是调总量。** 这条判据可以直接用于评估 `scripts/layer-scan.ts` 的三参数扫描结果。
- 跨维度在同一不变量下的比较已补做：三维改用拟能加权后，真实损失的层下份额仍有 34%–63%（NRC 只有 7%–17%），对比成立，不是权重假象。仍未做：按真实损失剖面成形的新层。

### 1. 三维强迫湍流中的 Λ（128³ 已完成：**它判定不了**）

见 `docs/forced-3d-128.md`。ν = 0.006、K·η = 1.37，Λ = 0.22–0.26（k = 4–9），与 64³ 大体一致，但 k = 8 处通量只剩耗散的一半，**这个黏性下没有惯性区**。要有平台须降黏性并用 256³ 以上，本机做不到。除非有大得多的算力，**不要再跑这一项**。

成本实测：专用三维求解器（`Solver3`/`scripts/forced-3d.ts`）128³ 约 3.5 分钟一个时间单位。同文早先记录的“20 分钟”是另一条路径（`SolverNd`）的数字。运行可续算：状态和统计在 `data/forced3d/<run>/`，任何时刻中断都可从仓库接着跑。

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

## 构建（环境问题，非代码问题）

`npm run build` 在本沙箱中失败，错误为 `CssSyntaxError: tailwindcss: globals.css:2:11354: Missed semicolon`。这发生在**所有**提交上，包括之前已经成功构建过的提交。`npm ci` 全量重装后依然失败，所以不是 node_modules 损坏。研究内容不受影响：`npm test`、`npm run typecheck`、`npm run lint` 全部通过。CI 也会因此失败，但这不代表研究内容有问题。下一轮如果 build 仍然失败，先检查 Tailwind/PostCSS 版本是否与 package-lock.json 一致。

## 本轮进展（径向错置）

`docs/radial-mismatch.md` 用已有的 128³ 逐壳层真值损失与先验抽取数据，解释了上述两个看似矛盾的结论，并否证了“把总量调对即可”的做法。新增：`scripts/radial-mismatch.py`、`scripts/doc-radial-mismatch.py`、`closure3()` 的 `nrc:<gain>`、LES 输出的 `mid` 字段、`results/radial-mismatch.json`、`results/radial-les.jsonl`。

二维的同类检查已补做（`scripts/radial-2d.ts`、`results/radial-2d.json`）：二维真实的拟能损失本来就集中在顶端，所以同一个剖面在二维是对的、在三维是错的——这解释了两个维度上成败相反的原因。仍未做：把“形状”作为设计目标去构造新闭合（现有的斜率闭合与 EDQNM 形状已正确，本文没有提出更好的）；以及在**同一个不变量**下跨维度比较（二维按拟能、三维按能量，两者的 k 权重不同，严格来说不是同一把尺）。

## 本轮进展（oracle 复核，已完成）

`docs/oracle-exact.md` 完成了 `docs/oracle-drain.md` 自己标注的待复核项：用逐壳层精确扣除（无速率、无上限）重做 oracle。结论分两半——tgv 上的差距是上限伪影，各向同性算例上"精确匹配真值仍更差"成立。新增量：**可施加比例**（真值抽取中粗网格壳层实际扣得动的部分），32³ 为 64%–94%、64³ 为 85%–87%；它与 oracle/NRC 误差比的相关系数为 −0.64（32³）、−0.72（64³，各 5 点）。新增 `scripts/oracle-exact.ts`（含 `verify` 子命令，已并入 `npm test`，守卫精确扣除的能量核算）、`scripts/doc-oracle-exact.py`、`results/oracle-exact-n{32,64}.json`；并把 `docs/oracle-drain.md` 的手写横幅移进 `scripts/doc-oracle.py`（此前重跑生成器会丢掉它）。

下一轮可做：可施加比例随分辨率的收敛（128³ 的 DNS 已在 `data/3d/subgrid-*.bin`，但需要 128³ 的粗网格对照，成本高）；以及把"可施加比例"作为闭合设计判据——若某壳层的真值抽取长期不可施加，说明该处谱已被闭合自身削得太低。

### 一次合并事故的记录（务必读完再合并）

本轮我在 `scripts/doc-oracle.py` 里加了自己的横幅，而并行会话在**文档**里手写了更完整的横幅（还引用了我没有的 `docs/oracle-recheck.md`）。合并时生成器取了我的版本、文档取了他们的版本，于是**重跑生成器会静默覆盖掉他们更完整的结论**。已修复：把他们的横幅移进生成器，现在 `python3 scripts/doc-oracle.py` 逐字复现已提交的文档。

教训有两条：

1. 合并后必须运行所有 `scripts/doc-*.py` 并检查 `git status --short docs` 是否为空。不为空就说明某个文档是手写的、会被生成器覆盖。
2. 同一问题可能有两个会话各自复核。**结论以证据更强的一方为准**：本轮 `oracle-recheck.md` 的"施加真值阻尼率"在 12/12 算例上优于 NRC，推翻了原判定；我的 `oracle-exact.md`（精确抽取，0/12）与之相容，已据此改写，不再声称"总体结论成立"。

## 文档维护（本轮修复）

- README 的扩展列表在多次并行合并中出现了重复条目，文档表格也漏了 13 个文件。已去重（按链接目标保留信息量最大的一条）并按文件名补全，描述取各文档标题。合并后请检查这两处。
- `docs/oracle-drain.md` 顶部的"待复核"横幅此前是手写在文档里的，重跑 `scripts/doc-oracle.py` 会把它抹掉。已移进生成器。**凡是写进文档的更正与横幅，都要写进生成器。**

## 构建坑（本轮修复）

- **Tailwind 会扫描仓库里的 Markdown、Python 和脚本注释。** 文档里的 CLI 占位符（如 `adaptive:<ln(1/R)>:<p>`）曾被提取成非法类名，导致 `next build` 报 `globals.css:2:14644 Missed semicolon`，而直接运行 PostCSS 不报错（它不会重新解析生成结果）。`src/app/globals.css` 已用 `@source not` 排除 `scripts/docs/results/data/weather-sr`。若再遇到同类错误，用 PostCSS `parse(output.css)` 定位生成规则，不要去改 CSS 源码本身。

## 已知的坑（都踩过）
- **同一账号可能有另一个会话同时推送不相关的大目录**（如 `weather-sr/`）。推送前先 fetch；合并时只解决 `package.json`/README 冲突，不要删除对方文件。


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
