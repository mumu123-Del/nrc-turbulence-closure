# Lean 验证：三维周期 Navier–Stokes

> 最新：任意振幅 Beltrami/ABC 流的整体解、ν≥0 逐点唯一性、后验 L² 误差界，见 [LARGE.md](LARGE.md)。千禧年问题未解决。

## 最新一轮：经典解唯一性、续延定理、Clay (B) 的有限时间等价形式

**千禧年问题仍未解决。** 本轮没有对任何新的初值类证明存在性；做的是把“还缺什么”写成一个机器检查过的精确命题。

| 定理 | 文件 | 内容 |
|---|---|---|
| `uniqueness_physical` | `NS/PhysicalUnique.lean` | 任意大小初值：同一初值的两个经典周期解在 t≥0 上相等 |
| `pressure_gradient_unique` | 同上 | ∇P 也唯一 |
| `navierStokes_small_unique` | 同上 | 小初值：经典解存在且唯一 |
| `uniqueness_window` | `NS/Continuation.lean` | 有限时间窗口 [0,τ] 上的唯一性（结论对 t<τ） |
| `continuation` | 同上 | [0,τ] 上的光滑解若在某 T<τ 处 (47/125)‖u(T)‖₋₁<ν，则有整体光滑解 |
| `energy_identity_classical` | `NS/Energy.lean` | E(t) + 2ν∫₀ᵗD = E(0)，E=Σ‖û‖²，D=Σ\|p\|²‖û‖² |
| `global_reaches_small` | 同上 | 每个整体光滑解都会在某时刻降到阈值以下 |
| `global_iff_reaches_small` | 同上 | 整体光滑解存在 ⇔ 某有限窗口上的光滑解降到阈值以下 |
| `feffermanB1_iff` | `NS/ClayReduction.lean` | `FeffermanB1` ⇔ 每个光滑周期初值都有这样的有限窗口解 |

### 怎样理解 `feffermanB1_iff`
- 这是经典的续延论证加“能量耗散迫使解最终变小”，**数学上不是新结果**；增量是形式化。
- 它没有降低问题难度：“每个初值都能在有限时间内降到阈值以下”与原问题同样困难。
- 它的用途是逐个初值的：对一个具体大初值，整体正则性只需证明**一个有限时间命题**。
  这给 `research/` 里的数值证书指明了 Lean 化的目标（尚未做：需要可检查的区间算术和 Galerkin 残差界）。
- 右端“存在有限窗口解”本身仍是存在性命题，不是有限计算；把近似解提升为真解的局部存在定理尚未形式化。
- `IsSolution1` 要求压强周期。这与 Clay 题述的勘误一致（“p(x+eⱼ,t)=p(x,t) 应在 (8) 中明确写出”）。

### 复查
`./verify.sh`，输出见 `verify.log`：无 `sorry`、无自定义公理、无 `native_decide`。

---

# 此前：‖u₀‖₋₁ < (125/47)ν 下的整体适定性与光滑性

环面 T³ = [0,2π]³，零均值实值无散场，‖u‖₋₁ = Σ|û_k|/|k|，‖u‖₁ = Σ|û_k||k|。记 d = ν − (47/125)‖u₀‖₋₁。

## 先说清楚

- **这不是千禧年问题的解。** 千禧年问题要求对任意大的光滑初值给结论；这里的存在、光滑部分仍是小初值定理。
- 小初值下的存在、唯一、`√t` 解析半径本身是经典结论（Lei–Lin 2011；Bae 2015；环面版本见
  [arXiv:2205.12383](https://arxiv.org/abs/2205.12383)）。本仓库的增量是：门槛 125/47 ≈ 2.660（此前文献 3√3/2 ≈ 2.598，约高 2.4%），
  以及这一整套结论由 Lean 检查。检索有限，不声称首创或纪录。
- 没有同行评审。Lean 保证“所写命题由所写定义推出”；命题是不是你关心的数学问题，需要人读定义。

## 物理空间主定理（`NS/Physical.lean`、`NS/Clay.lean`）

```
theorem navierStokes_small (ν) (hν : 0 < ν) (u0) (h : SmoothDatum u0)
    (small : 47 / 125 * critNorm u0 < ν) : ∃ u P, IsSolution ν u0 u P
theorem feffermanB_small (ν) (hν : 0 < ν) (u0) (h : SmoothDatum1 u0)
    (small : 47 / 125 * critNorm (v2pi u0) < ν) : ∃ u P, IsSolution1 ν u0 u P
```

- `IsSolution` / `IsSolution1`（周期 2π / 1）只用 ℝ×ℝ³ 上的函数和偏导数书写：u、P 在 [0,∞)×ℝ³ 上 C^∞，周期，
  u(0)=u₀，div u=0，逐点满足 ∂ₜu+(u·∇)u=νΔu−∇P。不含任何傅里叶概念，可直接人工审读。
- `FeffermanB1` 是千禧年命题 (B) 本身（周期 1、无外力），**只是 `Prop`，没有证明**。
  `feffermanB_small` 是它在小性条件下的特例。
- `critNorm u₀ = Σ_{p≠0} |û₀(p)|/|p|`；p=0 项因 x/0=0 自动为零，所以平均速度不受限制（用伽利略变换处理）。
  `v2pi u₀ (x) = u₀(x/2π)/2π`，尺度变换保持 ν 不变。
- `navierStokes_large_viscosity`：任意光滑周期初值，黏性足够大时可解（小性条件不会空洞）。
  `shear1_datum`、`shear1_ne_zero` 给出非零初值实例。
- 证明路线：`Moments.lean`（权重 (1+ε|p|)ⁿ 仍次可乘，ε→0 时小性保持，故各阶矩在 [0,∞) 上一致有界）→
  `Classical.lean`（各阶时间导数快速衰减的系数类对乘子和卷积封闭，合成为 C^∞ 函数）→
  `Solution.lean`（压力、逐点方程）→ `Physical.lean`（傅里叶反演、平均速度）→ `Clay.lean`（周期 1）。

这一步是标准数学（小初值光滑解），增量在于形式化与常数，不在解决开问题。

## 主定理 `NS.global_regularity`（`NS/Regularity.lean`）

设 ν>0，u₀ 实值、无散、零均值、有限能量（`Datum`），且 (47/125)‖u₀‖₋₁ < ν。则存在 u，满足：

1. u 是解类 `Mild` 中以 u₀ 为初值的解（逐模态积分方程，卷积绝对收敛）；
2. 对 t≥0 保持实值、无散；
3. **唯一**：`Mild` 中任何同初值的解都等于 u；
4. **解析**：t>0 时 Σ e^{(d/2)√(t/ν)|p|} |u_p(t)|/|p| ≤ ‖u₀‖₋₁ e^{d/(8ν)}（任意有限部分和）；
5. **光滑**：t>0 时对每个 n，Σ|p|ⁿ|u_p(t)| < ∞。

全部结论无 `sorry`，公理只有 `propext`、`Classical.choice`、`Quot.sound`。

## 定理清单

| 定理 | 文件 | 内容 | 本轮新增 |
|---|---|---|---|
| `paired_sq` | `NS/Pair.lean` | 逐对估计（平方平均） | |
| `scalar`, `tri_posDef` | `NS/Kernel.lean` | 一元核不等式；三角波正定 | |
| `nonlinear_bound` | `NS/Integrated.lean` | ‖P(u·∇u)‖₋₁ ≤ (47/125)‖u‖₋₁‖u‖₁ | |
| `galerkin_exists`, `apriori` | `NS/Galerkin.lean`, `NS/Apriori.lean` | Galerkin 解与一致先验界 | |
| `global_solution` | `NS/Global.lean` | 整体解（现在同时输出解析界） | 解析界 |
| `weighted_bound` | `NS/Gevrey.lean` | 任意偶的次可乘权重下同一常数 47/125 成立 | ✓ |
| `gevrey_apriori` | `NS/Gevrey.lean` | 与截断无关的解析先验界，半径显式 | ✓ |
| `uniqueness` | `NS/Unique.lean` | **任意大小**初值：`Mild` 类中解唯一（不要求小性、实值性、无散性） | ✓ |
| `global_regularity` | `NS/Regularity.lean` | 存在 + 唯一 + 解析 + 光滑 | ✓ |

## 这一轮用到的三个想法

1. **解析性不损失常数。** `nonlinear_bound` 实际控制的是逐对范数之和（`plus_le`）。乘上偶的、次可乘的权重
   e^{η|p|} 后，加权场仍是实值无散场，所以同一个 47/125 直接适用。时间项 η‖U‖₀ 由 AM–GM 吸收进耗散。
2. **唯一性只用逐模态 AM–GM。** |a_q||b_r| ≤ ε(|a_q||q|)(|b_r|/|r|) + (4ε)⁻¹(|a_q|/|q|)(|b_r||r|)，
   两两相加后接一个带 L¹ 权的 Gronwall（`gronwall_zero`），无需对无穷和用 Cauchy–Schwarz。
3. **低正则时间估计。** 非线性项在时间上只知道可积，`mode_bound` 用时间分割直接证明
   |y(T)| + λ∫|y| ≤ ∫|f|。

## 解类 `Mild` 的含义（需要人工核对）

u(0)=u₀；各模态连续；零均值；能量一致有界；‖u(t)‖₋₁ 一致有界；∫₀ᵗ‖u‖₁ 有限；
u_p(t) = u₀_p + ∫₀ᵗ(−ν|p|²u_p − i N_p(u)) ds，N_p(u) = Σ_q (p·u_q) P_p u_{p−q}。
需核对的定义：`NS.V, dot, Pr, wv, klen, term, Ninf, EBound, Datum, Mild`。
唯一性是在这个类里，**不是**在 Leray–Hopf 弱解类里。

## 仍然没有形式化

- ℝ³ 情形；端点 ‖u₀‖₋₁ = (125/47)ν。
- ~~物理空间的解的唯一性~~（已完成，见上）。
- 47/125 是否最优（浮点线性规划提示逐对核方法的极限约 0.375，未形式化）。
- 大初值：完全未触及。这正是千禧年问题所在。

## 复查

```sh
./verify.sh        # 需要 elan；下载 Mathlib 缓存后从头编译约 10–15 分钟（4 核、4 GB）
```

`gen_kernel.py` 由 `kernel_head.lean`、`kernel_tail.lean` 生成 `NS/Kernel.lean`；脚本只挑系数，正确性由 Lean 检查。

## 能量法稳定性（物理空间）

`NS.stability_L2`：两个经典周期解的 L² 距离按 `e^{KT}` 增长，证明用箱上周期散度定理 + 逐点加权能量不等式，不用傅里叶。见 [ENERGY.md](ENERGY.md)。仍未触及大初值的存在性。
