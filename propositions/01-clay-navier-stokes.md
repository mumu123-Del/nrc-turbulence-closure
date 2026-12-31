# 克雷千禧年问题（Navier–Stokes）的四个命题

## 来源原文

复制自 `mumu123-Del/Micaps-system`（分支 `main`，提交 `98a2773`）的 `navier-stokes/src/blowupContent.ts` 第 107 行：

> 克雷数学研究所的官方表述列出四个命题，证明其一即可：无外力时解始终光滑（A 为全空间，B 为周期区域），或允许光滑外力时存在爆破（C、D）。

## 四个命题（说明）

以下是对命题的说明，不是克雷官网的逐字原文。克雷官网页面（`claymath.org/millennium-problems/navier-stokes-equation`）在本次抓取中没有返回正文，所以逐字原文需要以官网为准。

- **(A)** 全空间 ℝ³：光滑、无散的初值，且无外力，存在整体光滑解。
- **(B)** 周期区域（周期 1 的 T³）：同 (A)，无外力，存在整体光滑解。
- **(C)** 全空间 ℝ³：存在光滑的外力和光滑的有限能量初值，使解在有限时间内爆破（不光滑）。
- **(D)** 周期区域：同 (C)。

## 形式化对应

本仓库 `lean/NS/Clay.lean` 中：

- `FeffermanB1`：命题 (B) 的 Lean 表述（周期 1，无外力，`IsSolution1` 的存在性）。这是一个 `Prop`，**没有证明**。
- `feffermanB_small`：(B) 在小初值条件下的特例，已证明。

(A)、(C)、(D) 在本仓库中**没有**对应的 Lean 定义。
