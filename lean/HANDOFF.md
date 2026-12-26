# 交接（Lean 线）

仓库就是硬盘：分支 `folk`，源码在 `lean/`，网页在 `lean-dashboard/`。**不要把任何访问令牌写进仓库。**
同一分支上有其他代理在提交（如 `omnisat/`），推送前先 `git fetch` 再 rebase。

## 状态
已完成：`global_regularity`、`uniqueness`、`gevrey_apriori`；物理空间经典解 `navierStokes_small`、
`feffermanB_small`（Clay 命题 (B)、周期 1、小性条件下）。**千禧年问题未解决**，`FeffermanB1` 仅为 `Prop`。
`lean/verify.sh` 复查（输出存于 `lean/verify.log`）。网页源码在 `lean-dashboard/`。

## 复现环境
```sh
curl -sSfL https://raw.githubusercontent.com/leanprover/elan/master/elan-init.sh | sh -s -- -y --default-toolchain none
export PATH=$HOME/.elan/bin:$PATH && cd lean && ./verify.sh
```
4 核 / 4 GB / 约 10 GB 磁盘即可；首次下载缓存约数分钟，全量编译约 15 分钟。长命令请放后台。

## 下一步，按价值排序
1. **物理空间唯一性**：任一 `IsSolution` 的傅里叶系数属于 `Mild`，再用 `uniqueness`。较直接。
2. **降低常数 47/125**：逐对核方法的浮点极限约 0.375；要突破须利用三模态以上的相消（未尝试）。
3. ℝ³ 版本（Clay 命题 (A)）：估计换成积分，存在性需另做紧性。
4. 大初值的具体实例：`research/continuum/` 的浮点证书改为 Lean 可检查的区间算术。
5. 请懂 PDE 的人审 `SmoothDatum1`、`IsSolution1`、`FeffermanB1`。
不要做的事：不要把小初值定理说成解决了千禧年问题；不要用改定义、加公理的方式“证明” `FeffermanB1`。

## 坑
- 对含 `Ninf`（无穷和）的项做带占位符的合一会超时；用 `attribute [local irreducible] Ninf` 并显式写类型。
- `uIcc_of_le` 在 `open Finset Set` 下有歧义，写 `Set.uIcc_of_le`。
- 含 `Complex.exp` 的 `ec`、含 `sqrt` 的 `klen` 参与合一会让 `whnf` 超时：抽象成通用引理，或
  `attribute [local irreducible]`，并给 `summable_mul_of_summable_norm` 等显式传 `f g`。
- `open Set Finset` 同开时 `Ici`、`univ` 有歧义；`prod_le_prod` 的带非负假设版本叫 `prod_le_prod₀`。
