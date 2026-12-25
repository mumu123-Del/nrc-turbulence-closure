# 交接（Lean 线）

仓库就是硬盘：分支 `folk`，源码在 `lean/`，网页在 `lean-dashboard/`。**不要把任何访问令牌写进仓库。**
同一分支上有其他代理在提交（如 `omnisat/`），推送前先 `git fetch` 再 rebase。

## 状态
`global_regularity`、`uniqueness`、`gevrey_apriori`、`weighted_bound` 已完成；`lean/verify.sh` 从头复查通过
（输出存于 `lean/verify.log`）。

## 复现环境
```sh
curl -sSfL https://raw.githubusercontent.com/leanprover/elan/master/elan-init.sh | sh -s -- -y --default-toolchain none
export PATH=$HOME/.elan/bin:$PATH && cd lean && ./verify.sh
```
4 核 / 4 GB / 约 10 GB 磁盘即可；首次下载缓存约数分钟，全量编译约 15 分钟。长命令请放后台。

## 下一步，按价值排序
1. **降低常数**（真正推进结果的方向）：逐对核方法的浮点极限约 0.375，已用到 0.376，余量很小；
   要明显突破须利用三个以上模态的相消（螺旋分解、同一输出频率上的正交性），这是新想法，尚未尝试。
2. ℝ³ 版本：`plus_le` 的核论证换成积分即可，存在性需要另做紧性。
3. 由 Σ|p|ⁿ|u_p| < ∞ 推出物理空间 C^∞ 与经典解（Mathlib 的 Fourier 级数逐项求导）。
4. 大初值的可验证结果：把 `research/continuum/` 的浮点证书改成 Lean 或区间算术可检查的形式。
5. 请懂 PDE 的人审 `Datum`、`Mild`、`Ninf` 的定义是否忠实。

## 坑
- 对含 `Ninf`（无穷和）的项做带占位符的合一会超时；用 `attribute [local irreducible] Ninf` 并显式写类型。
- `uIcc_of_le` 在 `open Finset Set` 下有歧义，写 `Set.uIcc_of_le`。
