# 能量法稳定性定理（物理空间，无傅里叶）

文件：`NS/Box.lean`、`NS/Calc.lean`、`NS/Stab.lean`、`NS/PhysEnergy.lean`。

## 结论（`NS.stability_L2`）

设 ν ≥ 0，`(u,P)`、`(v,Q)` 是周期 1 的光滑经典解（`IsSolution1`，初值 u₀、v₀）。则对任意 T > 0 存在 K ≥ 0
（只依赖 v 与 T），使

    ∫_{[0,1]³} |u(T,x) − v(T,x)|² dx  ≤  e^{2KT} · ∫_{[0,1]³} |u₀(x) − v₀(x)|² dx.

`NS.same_data_L2`：同一初值的两个经典解在每个正时刻的 L² 距离为零。

**这是“解若存在，则连续依赖于初值”，不是存在性，与千禧年问题无关。** 物理空间的唯一性本仓库已由
`NS/PhysicalUnique.lean`（傅里叶路线）给出；这里是独立的第二条路线，并多给出定量的稳定性估计。

## 证明路线（全部在 Lean 中）

1. `Box.box_div`：Mathlib 的箱上散度定理在 `[0,T]×[0,1]³ ⊂ ℝ⁴` 上的周期版本，侧面抵消，只剩两个时间切片。
2. `Calc.div_le`：对场
   `F₀ = e^{-2Kt}|w|²`，`F_{j+1} = e^{-2Kt}(u_j|w|² − ν∂_j|w|² + 2 w_j π)`（w = u−v，π = P−Q），
   逐点有 `∂_tF₀ + Σ_j ∂_jF_{j+1} = e^{-2Kt}(−2K|w|² − 2ν|∇w|² − 2 w_i w_j ∂_j v_i) ≤ 0`，
   只要 `|∂_j v_i| ≤ K/3`。用到 div u = div v = 0 与两个动量方程，核心是一个 `linear_combination`。
   所有导数都取在 `S3 = [0,∞)×ℝ³` 内（`fderivWithin`），所以直到 t = 0 都成立。
3. `Stab.energy_ineq`：把 `IsSolution1` 的 `derivWithin`/`pd` 翻译成 `D`（`pd_D`、`derivWithin_D`、`pd_pd_D`），
   验证场 C¹ 且空间周期，取紧集上的界定 K，套 `box_div`。
4. `Stab.stability`、`PhysEnergy.stability_L2`：整理成上面的不等式。

公理：只有 `propext`、`Classical.choice`、`Quot.sound`（见 `Check.lean`）。无 `sorry`。

## 没有做的
- 周期 2π 的 `IsSolution`（可由尺度变换 `v2pi` 化到周期 1）。
- 由 L² 距离为零推出逐点相等（需要连续性 + 周期延拓）。
- 任何大初值的存在性或正则性。
