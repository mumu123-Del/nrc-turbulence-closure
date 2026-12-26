# 三维 Navier–Stokes：三条证明线的审计（2026 年 12 月下旬）

本文区分三种情况：**本仓库机器检查过**、**外部声称（本仓库未复核）**、**未解决**。
外部信息来自公开网页和上游仓库，可能过时，请以原文为准。

## 1. 一句话结论

本仓库**没有解决**整体正则性问题，而且目标方向本身现在有争议：
若 Alpöge–Buckmaster 的无外力爆破成立，整体正则性（Clay 命题 A、B）是**假的**，任何“证明正则性”的路线都走不通。

## 2. 三条线

| 线 | 结论 | 回答整体正则性吗 | 验证状态 |
|---|---|---|---|
| OpenAI（2026-09-08） | 带光滑外力的有限时间爆破：Clay (C)、(D) | **不回答**。(A)、(B) 要求外力为零 | Lean 仓库公开；Clay 于 09-11 称问题“apparently been settled”，评审仍在进行。本仓库未编译其代码 |
| Alpöge–Buckmaster（2026-11-20，Claude 协助） | **无外力**爆破：否定 (A)、(B) | 回答（否定） | **条件性**。见第 3 节。本仓库未编译其 60 万行 Lean |
| 本仓库 `lean/` | 小初值整体光滑解、经典解唯一、续延定理、(B) 的有限时间等价形式 | 不回答 | 全量重编通过，见 `lean/verify_bridge.log` |

## 3. Alpöge–Buckmaster 这条线缺什么

依据上游仓库 `tristanbuckmaster/navier-stokes`（提交 `ad53419`，仅两次提交）及其 README、issues：

1. **数值证书没有发布。** 论文只给了哈希 `3f7a335b…b22c5`。issue #6、#9 在催问；issue #8 指出连哈希算法和序列化方式都没说明。
2. **区间算术核验（Arb/FLINT，128 位）不在仓库里**，也不属于 Lean 形式化。
3. 上游自述：11 月 20 日打了一个补丁，**打补丁后的包没有重新编译**。
4. 因此 Lean 部分最多给出“若证书数据满足 `CellSystemCondition`，则爆破”。前提是否可满足，目前外界无法检查。

读者 issue（均未见定论，不应当作已发现的错误）：
- #3 给出不等式 (B.20) 的一个试验构型；作者同时指出 Lean 的 `plane_joins` 条件排除了该构型。
- #27 指出 `small_third` 比论文 (7.27) 弱，论文到 Lean 的桥接需要未写明的条件 ε ≤ 1。
- #26 指出有 8 个定理没有进入 comparator 检查。

关于 OpenAI：arXiv:2610.08144（Bastounis–Circelli–Hansen）指出其 Lean 与论文文字在个别引理上不一致（如引理 8.6 需要 m+5 阶而非 m+4 阶导数）。该文**没有**说定理错误。

## 4. 本轮新增：桥接定理

`lean/NS/Bridge.lean` 把上游 `Challenge.lean` 中的 `BreakdownOnTorus`（逐字抄录定义）与本仓库的 `FeffermanB1` 接起来：

| 定理 | 内容 | 是否依赖外部声称 |
|---|---|---|
| `not_feffermanB1_of_torus_breakdown` | `BreakdownOnTorus → ¬ FeffermanB1` | 作为假设出现 |
| `no_solution_imp_large` | 没有整体解的初值必有 ν ≤ (47/125)‖u₀‖₋₁ | 否（无条件） |
| `stays_large` | 这种初值的任何有限窗口解，窗口内始终不低于阈值 | 否（无条件） |
| `breakdown_datum_large` | 若上游爆破成立，则每个 ν 都有一个“大”的无解初值 | 作为假设出现 |

机器检查结果（`lean/verify_bridge.log`）：原有模块（提交 0e96044 快照）全量编译通过，18495 个任务；`Check.lean` 与 `CheckBridge.lean` 列出的定理只依赖 `propext`、`Classical.choice`、`Quot.sound`；抄录的 8 个定义与上游逐字一致（忽略空白）。注意上游用 Lean v4.33.1，本仓库用 v4.37.0，定义文字相同但 Mathlib 版本不同。

意义与局限：
- 两套定义由不同的人各自写成。桥接能编译通过，说明上游的环面爆破命题和本仓库的 (B) **确实互相矛盾**，不存在周期、压强、时间导数约定上的缝隙。这是对上游*命题表述*的一项独立检查，**不是**对其证明的检查。
- 数学上这一步是初等的（换坐标、比较定义），不是新结果。
- 后两个无条件定理是小初值定理的逆否形式。

## 5. 对研究方向的建议

1. **停止以“证明大初值整体正则性”为目标**，至少在上游证书被独立核验或否定之前。
2. 证书一旦发布，最有价值的工作是独立复核：用另一套区间算术实现检查 `CellSystemCondition` 的十五个条件，并在大内存机器（建议 ≥ 64 GB）上编译上游 `lean/`（打补丁后的版本），跑 comparator。
3. 若证书核验失败，(A)、(B) 重新完全开放，本仓库的 `feffermanB1_iff` 仍然可用。
4. 本仓库 `research/` 的大初值逐点证书不受影响：它针对具体初值，与爆破初值的存在并不矛盾。

## 6. 关于上游爆破与已知理论的相容性（非形式化的粗查）

上游的剖面要求 |W(s,y)| ≤ C/(1+|y|)，且离散自相似。Escauriaza–Seregin–Šverák 定理要求爆破时 L³ 范数无界；
1/|y| 尾部恰好处在 L³ 的对数发散边界上，所以没有直接矛盾。这只是一致性检查，不构成任何支持证据。

## 来源

- https://openai.com/index/navier-stokes-solution/
- https://github.com/openai/NavierStokesAndEuler
- https://github.com/tristanbuckmaster/navier-stokes
- https://arxiv.org/abs/2610.08144

## 7. 追加复核

并行会话新增的 `Beltrami`（任意振幅 ABC 流整体解）、`Large`（逐点唯一性）、`Residual`（后验 L² 误差界）在提交 c012e7a 上独立重编通过，公理仅三条标准公理（`lean/verify_independent_c012e7a.log`）。它们与爆破声称相容：爆破只要求*存在*某个坏初值。
