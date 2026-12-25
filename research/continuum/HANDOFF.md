# 交接：连续振幅区间证书

仓库就是硬盘：源码、31 个区间证书、复算记录都已提交，克隆即可继续。默认分支 `folk`。

## 已完成
- `cover.cpp`：对称子空间（余弦/正弦基）+ 振幅级数 + 对称化 Leray 常数。
- [0, 14] 全覆盖（`results/coverage.json`），`verify.sh` 复算 31/31（4 核约 2.5 分钟），`selftest.cpp` 通过。
- 证明 `PROOF.md`（由 `report.py` 从 `PROOF.template.md` 生成，改模板）。
- 展示页源码快照 `webapp-snapshot.tar.gz`（Next.js + Drizzle + PostgreSQL；解压后 `npm ci && npx drizzle-kit push && npm run build && npm start`）。

## 待办，按价值
1. **验证强度**：用区间算术（或 MPFR / Rust 二次实现）复算 31 个证书；目前只有一套实现（旧 `certify.cpp` 只在 A = 3、6、10 三点交叉）。
2. 请懂 PDE 的人审 `PROOF.md` 引理 2 和第 4、5 节。
3. 超过 14：瓶颈是先验舍入界（残差约 7e-6 不随 N 下降）。可用扩展精度残差或逐项滚动误差界；之后还需更大的 N。
4. 复核 Zenodo 23677397（Lean，换算后 A/ν ≤ 4.54）与 arXiv:2609.16157 的 Taylor–Green 范围，补全文献表。
5. 把同一方法用到其他对称族（ABC 型、Kida 涡）或双参数族。
6. 换 L²/H^s 型误差估计（对流项反对称，增长指数可能远小于 ℓ¹ 列范数）——这是突破 e^Λ 的主要希望，尚未尝试。

## 试过且无效
误差范数换成 χ⁻σ（0.5/0.75/1.25）：Λ 基本不变。放宽 Y（0.2、0.5）：无法越过 14.5。

## 坑
- 步长启发式阈值要相对 Y 写，否则会缩到 2⁻¹⁶ 原地打转。
- `pkill -f` 会匹配到自己的 shell，用 `pkill -x cover`。
- 不要把任何访问密钥写进仓库。
