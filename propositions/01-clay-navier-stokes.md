# 克雷千禧年问题（Navier–Stokes）的四个命题

## 一、来源原文（Micaps-system）

复制自 `mumu123-Del/Micaps-system`（分支 `main`，提交 `98a2773`）的 `navier-stokes/src/blowupContent.ts` 第 107 行：

> 克雷数学研究所的官方表述列出四个命题，证明其一即可：无外力时解始终光滑（A 为全空间，B 为周期区域），或允许光滑外力时存在爆破（C、D）。

## 二、官方原文（Fefferman 的问题描述）

来源：Charles L. Fefferman，《Existence and Smoothness of the Navier–Stokes Equation》，克雷数学研究所官方 PDF：
https://www.claymath.org/wp-content/uploads/2022/06/navierstokes.pdf

以下为该 PDF 的逐字摘录（英文），其后是中文说明。

**(A)** *Existence and smoothness of Navier–Stokes solutions on ℝ³.* Take ν > 0 and n = 3. Let u◦(x) be any smooth, divergence-free vector field satisfying (4). Take f(x, t) to be identically zero. Then there exist smooth functions p(x, t), uᵢ(x, t) on ℝ³ × [0, ∞) that satisfy (1), (2), (3), (6), (7).

中文：ν > 0，n = 3。取任意满足 (4) 的光滑无散初值 u◦，外力 f ≡ 0。则存在在 ℝ³ × [0, ∞) 上光滑、满足 (1)(2)(3)(6)(7) 的 p、u。

**(B)** *Existence and smoothness of Navier–Stokes solutions in ℝ³/ℤ³.* Take ν > 0 and n = 3. Let u◦(x) be any smooth, divergence-free vector field satisfying (8); we take f(x, t) to be identically zero. Then there exist smooth functions p(x, t), uᵢ(x, t) on ℝ³ × [0, ∞) that satisfy (1), (2), (3), (10), (11).

中文：同 (A)，但初值满足周期条件 (8)，外力为零，解满足周期条件 (10)(11)。

**(C)** *Breakdown of Navier–Stokes solutions on ℝ³.* Take ν > 0 and n = 3. Then there exist a smooth, divergence-free vector field u◦(x) on ℝ³ and a smooth f(x, t) on ℝ³ × [0, ∞), satisfying (4), (5), for which there exist no solutions (p, u) of (1), (2), (3), (6), (7) on ℝ³ × [0, ∞).

中文：存在满足 (4)(5) 的光滑无散初值 u◦ 与光滑外力 f，使 (1)(2)(3)(6)(7) 在 ℝ³ × [0, ∞) 上没有解。（注意：这是“不存在光滑且有界能量的整体解”，不是“解在有限时间内爆破”。）

**(D)** *Breakdown of Navier–Stokes solutions on ℝ³/ℤ³.* Take ν > 0 and n = 3. Then there exist a smooth, divergence-free vector field u◦(x) on ℝ³ and a smooth f(x, t) on ℝ³ × [0, ∞), satisfying (8), (9), for which there exist no solutions (p, u) of (1), (2), (3), (10), (11) on ℝ³ × [0, ∞).

中文：存在满足 (8)(9) 的光滑无散周期初值与光滑外力，使周期解（(10)(11)）不存在。

## 三、关键条件（官方原文中的 (4)(5)(8)(9)，摘要）

- (4) 初值及其各阶导数对所有 K 有 `|∂ᵅu◦(x)| ≤ C_{αK}(1+|x|)^{−K}`；(5) 外力的类似衰减条件，且在 `(1+|x|+t)` 上。
- (6)(7) 光滑、有界能量：`∫|u(x,t)|² dx < C` 对所有 t ≥ 0。
- (8)(9)(10)(11) 周期版本：初值与外力以 1 为周期；解对 x 周期、光滑；压强也要求周期（这一点是勘误中加入的）。

## 四、与本仓库已有的形式化对应

`lean/NS/Clay.lean`：

- `FeffermanB1`：(B) 的 Lean 表述（周期 1，零外力，存在光滑周期解）。是一个 `Prop`，**未证明**。
- `feffermanB_small`：(B) 在小初值下的特例，已证明。

(A)、(C)、(D) 在本仓库中没有对应的 Lean 定义。
