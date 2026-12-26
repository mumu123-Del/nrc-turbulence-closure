# 大初值显式解、逐点唯一性、后验误差界

**千禧年问题仍未解决。** 下面三项在数学上都是经典结果，本仓库新增的只是 Lean 形式化。

文件：`NS/Beltrami.lean`、`NS/Large.lean`、`NS/Residual.lean`（只依赖能量法链 `Box → Calc → Stab`，不依赖傅里叶链）。
公理检查：`CheckPhys.lean`，输出 `verify_phys.log`：只有 `propext`、`Classical.choice`、`Quot.sound`。

## 1. 旋度特征场的整体解（任意大小）
`NS.Phys.beltrami_solution`：u₀ 光滑、周期 1、无散、curl u₀ = κu₀，则
`u = e^{-νκ²t}u₀`、`P = -e^{-2νκ²t}|u₀|²/2` 是经典解。`abc_global`：任意振幅 A、B、C 的 ABC 流。

**限度**：这类初值的非线性项是纯梯度，被压强完全抵消，所以问题实际上是线性的。
它不给一般大初值任何信息；也没有证明这些解附近的扰动整体存在。

## 2. 逐点唯一性（周期 1，ν ≥ 0）
`classical_unique1`：同一初值的两个光滑经典解在 t ≥ 0 上逐点相等，ν = 0（Euler）也成立。
此前 `uniqueness_physical`（傅里叶路线）要求 ν > 0、周期 2π。`beltrami_unique`：所以第 1 节的解是唯一的经典解。

## 3. 后验 L² 误差界
`aposteriori_L2`：u 是经典解，v 是任意光滑周期无散场（如数值近似解），Q 任意周期压强，
R = ∂ₜv + (v·∇)v − νΔv + ∇Q。则对 T > 0 有 K ≥ 0（只依赖 v、T）使

    e^{-(2K+1)T} ‖u(T)−v(T)‖² ≤ ‖u(0)−v(0)‖² + ∫∫_{[0,T]×[0,1]³} |R|².

**限度**：
- 假设真解 u 存在，所以**不是**存在定理，不能单独用来证明大初值的整体正则性。
- 只控制 L²，而 `continuation` 需要的阈值在 X⁻¹ 范数里。
- `aposteriori_L2_explicit`：显式版本。只要在 [0,T]×[0,1]³ 上 |∂ⱼvᵢ| ≤ K/3，就有
  ‖u(T)−v(T)‖² ≤ e^{(2K+1)T}(‖u(0)−v(0)‖² + ∫∫|R|²)。常数很粗（指数增长），长时间区间上界会很差。

## 桥接到 `IsSolution1`（`NS/LargeBridge.lean`）
`feffermanB1_curlEigen`、`feffermanB1_abc`：命题 (B)（周期 1）对这类初值成立。
检查方式：`python3 stub_bridge_check.py && lake env lean BridgeStubCheck.lean`，即把 `R3`、`pd`、`SmoothDatum1`、
`IsSolution1` 从源文件逐字抽出后编译（日志 `verify_bridge_stub.log`）。**尚未**在完整傅里叶链上直接编译
（2 GB 机器太慢）。下一轮请运行 `lake build NS.LargeBridge`，通过后在 `NS.lean` 中加入 import。

## 下一步
1. 后验**存在**定理（仍是交接清单第 1 项）：需要对扰动方程 w = u − v 重做 Galerkin 构造。
2. 改进常数（用应变张量的最大特征值代替 |∂ⱼvᵢ| 的上界）。
3. 大 Beltrami 流小扰动的整体存在性（经典稳定性结果，依赖第 1 项的机器）。
