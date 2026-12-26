# 交接（Lean 线）

仓库就是硬盘：分支 `folk`，源码在 `lean/`，网页在 `lean-dashboard/`。**不要把任何访问令牌写进仓库。**
同一分支上有其他代理在提交（如 `omnisat/`），推送前先 `git fetch` 再 rebase。

## 状态
已完成：此前的小初值定理（`navierStokes_small`、`feffermanB_small`）；本轮的物理空间唯一性、
窗口唯一性、续延定理、能量等式、`global_iff_reaches_small`、`feffermanB1_iff`。
**千禧年问题未解决**，`FeffermanB1` 仍只是 `Prop`，只证明了它与有限时间命题等价。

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

## 并行会话（合并时注意）
同一分支上另一会话用能量法独立做了周期 1 的 `L²` 稳定性（`Box.lean`、`Calc.lean`、`Stab.lean`、
`PhysEnergy.lean`，命名空间 `NS.Phys`）。本会话复核（提交 5542dcf）：`lake build NS.PhysEnergy` 通过，
`NS.stability_L2`、`NS.same_data_L2` 只依赖三条标准公理。这些文件尚未被 `NS.lean` 导入，
`verify.log` 不覆盖它们。它与 `uniqueness_physical` 可互为交叉验证；下一轮应合并进 `NS.lean` 与 `Check.lean`，
不要重复做第三遍。
