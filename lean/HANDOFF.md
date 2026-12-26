# 交接（Lean 线）

仓库就是硬盘：分支 `folk`，源码在 `lean/`，网页在 `lean-dashboard/`。**不要把任何访问令牌写进仓库。**
同一分支上有其他代理在提交（如 `omnisat/`），推送前先 `git fetch` 再 rebase。

## 最新一轮（大初值显式解 / 唯一性 / 后验误差界）
见 [LARGE.md](LARGE.md)。新文件 `Beltrami.lean`、`Large.lean`、`Residual.lean` 已编译，只用三条标准公理。
**千禧年问题未解决**；后验结果是误差界，不是存在定理。
`NS/Imports.lean` 用按需导入代替 `import Mathlib`：2 GB 机器上能量法链每个文件约 1 分钟；
傅里叶链仍 `import Mathlib`，在 2 GB 上每个文件要数分钟。单独检查新结果：
`lake exe cache get && lake build NS.Large NS.Residual && lake env lean CheckPhys.lean`。
注意：在后台脚本里 `sh` 没有 `time`；`pkill -f "lake build"` 会杀掉自己的 shell，写成 `"[l]ake build"`。

**下一轮第一件事**：`cd lean && lake exe cache get && lake build NS.LargeBridge`。本轮在 2 GB 机器上编到
`NS.Unique` 通过，之后的 `Regularity → Classical → Solution → Physical → Clay → LargeBridge` 因时间不够未编
（这些旧文件此前已验证过，本轮未改动它们）。通过后在 `NS.lean` 加 `import NS.LargeBridge`，再跑一次 `./verify.sh`。
另外 `Box.lean`、`Calc.lean` 的 import 本轮改为 `NS.Imports`，`PhysEnergy.lean` 也要在这次完整编译中确认。

**方向提醒**：另一会话的审计（[HANDOFF_BRIDGE.md](HANDOFF_BRIDGE.md)、`../docs/ns-status-2026-12.md`）记录了外部的无外力爆破声称
（未核实、条件性）。投入“大初值整体正则性”之前请先读它。

## 状态
已完成：此前的小初值定理（`navierStokes_small`、`feffermanB_small`）；本轮的物理空间唯一性、
窗口唯一性、续延定理、能量等式、`global_iff_reaches_small`、`feffermanB1_iff`。
**千禧年问题未解决**，`FeffermanB1` 仍只是 `Prop`，只证明了它与有限时间命题等价。


**本轮（能量法）**：`Box.lean`、`Calc.lean`、`Stab.lean`、`PhysEnergy.lean`，见 [ENERGY.md](ENERGY.md)。
结论 `NS.stability_L2`：任意两个周期 1 的经典解满足 `‖u(T)−v(T)‖² ≤ e^{2KT}‖u₀−v₀‖²`（K 只依赖 v、T）。
这是“解若存在则连续依赖初值”，与存在性无关；物理空间唯一性已有傅里叶版（`PhysicalUnique.lean`），这里是独立的第二条路线。

## 复现环境
```sh
curl -sSfL https://raw.githubusercontent.com/leanprover/elan/master/elan-init.sh | sh -s -- -y --default-toolchain none
export PATH=$HOME/.elan/bin:$PATH && cd lean && ./verify.sh
```
4 核 / 4 GB / 约 10 GB 磁盘即可；首次下载缓存约数分钟，全量编译约 15 分钟。长命令请放后台。

## 下一步，按价值排序
1. **后验局部存在定理**：给定光滑近似解 v 及其残差 R，若某个可计算的不等式成立，则真解在 [0,T] 上存在
   且离 v 很近。配合 `continuation`，一个大初值的整体正则性就变成对 v 的有限检查。
   `research/certify.cpp` 与 `docs/regularity-certificate.md` 里有纸面版本（引理 1、2）。
2. 在 Lean 中用区间/有理算术检查一个小截断的证书（如 Taylor–Green A=4，超出小初值门槛 3.26）。
3. 降低常数 47/125（浮点极限约 0.375，收益很小）。
4. ℝ³ 版本（Clay (A)）。
5. 请懂 PDE 的人审 `IsSolution`、`IsSolutionOn`、`FeffermanB1`。
不要做的事：不要把等价形式或小初值定理说成解决了千禧年问题；不要用改定义、加公理的方式“证明” `FeffermanB1`。

## 坑
- `lemma JS.dX` 的陈述里裸写 `dX` 会指向正在定义的引理自身，报 `whnf` 超时；写全名 `NS.dX`。
- `(pd j f x : ℂ)` 会把 `pd` 推成复值版本；写 `((pd j f x : ℝ) : ℂ)`。
- 4 GB 机器上单文件编译用 `lake env lean -M 3000 文件 -o ....olean`，避免内存抖动。
- 对含 `Ninf`（无穷和）的项做带占位符的合一会超时；用 `attribute [local irreducible] Ninf` 并显式写类型。
- `uIcc_of_le` 在 `open Finset Set` 下有歧义，写 `Set.uIcc_of_le`。
- 含 `Complex.exp` 的 `ec`、含 `sqrt` 的 `klen` 参与合一会让 `whnf` 超时：抽象成通用引理，或
  `attribute [local irreducible]`，并给 `summable_mul_of_summable_norm` 等显式传 `f g`。
- `open Set Finset` 同开时 `Ici`、`univ` 有歧义；`prod_le_prod` 的带非负假设版本叫 `prod_le_prod₀`。
- 能量法文件的坑：`DifferentiableWithinAt.add/mul` 给出 `f + g` 形式而不是 `fun q => f q + g q`，`rw` 对不上；
  用 `Calc.lean` 里的 `dAdd/dSub/dMul/dCmul`。`Fin.succ 0` 会被 simp 化成 `1`：用 `Ds_eq/Dt_eq` 而不是 `simp [Ds]`。
  `(3 : WithTop ℕ∞) ≤ ∞` 用 `WithTop.coe_le_coe.2 le_top`（`exact_mod_cast` 不行）。`ContDiffOn.const_mul` 不存在，用
  `contDiffOn_const.mul`。有限和的连续性叫 `continuousOn_finsetSum`。单文件迭代：先
  `lake env lean NS/X.lean -o .lake/build/lib/lean/NS/X.olean` 生成依赖的 olean，再编下一个文件。

## 并行会话（合并时注意）
同一分支上另一会话用能量法独立做了周期 1 的 `L²` 稳定性（`Box.lean`、`Calc.lean`、`Stab.lean`、
`PhysEnergy.lean`，命名空间 `NS.Phys`）。本会话复核（提交 5542dcf）：`lake build NS.PhysEnergy` 通过，
`NS.stability_L2`、`NS.same_data_L2` 只依赖三条标准公理。这些文件现已被 `NS.lean` 导入、`Check.lean` 检查，日志见 `verify_energy.log`（`verify.log` 仍是旧的，下次完整
`./verify.sh` 时一并刷新）。它与 `uniqueness_physical` 可互为交叉验证，不要重复做第三遍。
