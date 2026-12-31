# 从 Peano 公理出发的算术（基础层）

- `Peano.lean`：自然数 `N` 由两条构造规则定义（`zero`、`succ`），加法、乘法递归定义，证明了 `add_comm`、`add_assoc`、`zero_mul`、`succ_mul` 等基本定理。
- `check.log`：`lean Peano.lean` 的输出，内含 `#print axioms`，结果显示所列定理不依赖任何公理（包括 Lean 的标准公理）。

**本目录与 Navier–Stokes 和克雷命题没有关系。** 它只是算术的基础构造，供以后做真实的机器检查时使用。
