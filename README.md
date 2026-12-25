# 无反射级串闭合（NRC）

用于二维湍流大涡模拟的次网格闭合。它把网格截断当作尺度空间中的开放边界，从流场中实测拟能向小尺度输送的速度，据此确定截断附近应当吸收多少。不需要逐例调参，也不需要高分辨率资料。

![同一初始场演化到 t = 2.55 时的涡度，从左到右为直接数值模拟、Jansen–Held 闭合和 NRC](docs/lab.jpg)

自由衰减算例，t = 2.55。左：256² 直接数值模拟。中：64² 网格上的 Jansen–Held 闭合，与真值的相关系数为 0.79。右：64² 网格上的 NRC，相关系数为 0.96。

## 检验结果

涡度场的相对误差，128² 网格，真值为 512² 直接数值模拟（DNS）。检验样本与确定参数时用的样本不重复。Jansen–Held 是常用的反向散射闭合，系数取自 DNS；超黏性的强度直接在检验集上逐例挑选最优。

| 128² 网格 | 自由衰减（9 例） | 大尺度强迫（9 例） | 小尺度强迫（18 例） | β 平面急流（6 例） |
|---|---:|---:|---:|---:|
| Jansen–Held | 26.7% | 27.3% | 38.0% | 16.8% |
| 超黏性，逐例调参 | 23.3% | 22.7% | 32.4% | 13.6% |
| **NRC，仅换闭合** | 22.5% | 21.7% | 33.8% | 12.6% |
| **NRC，完整方法** | 12.6% | 10.7% | 14.9% | 6.3% |

- “仅换闭合”与两种对照方法使用相同的波数范围；“完整方法”还用移相去混叠把可用波数从 n/3 扩到 n/2 − 1，耗时为 1.4–1.8 倍。
- 完整方法的误差比 Jansen–Held 低 53%–63%，其中大部分来自扩带这项已有技术，只换闭合时低 11%–25%。
- 误差与逐例调参的超黏性大致相当，但 NRC 不用调参，能量和拟能的偏差也更小。

推导、检验设置、消融实验和文献见[推导与检验](docs/turbulence.md)。

## 扩展研究

- **[AFSC 的完善](docs/afsc.md)**：补做了原 AFSC 研究列出的四项不足。512² 统计稳态下能谱斜率是 −3.7 而不是 −3，原因是摩擦使拟能通量沿途衰减。把双平衡改由实测谱通量决定后（AFSC-F），大尺度强迫算例的预报误差从 37.0% 降到 21.6%，与 NRC 持平；但通量要求的 α 始终顶到上限，数据不支持“分数阶”。
- **[三维闭合为什么失效，以及怎样修好](docs/subgrid-3d.md)**：从 128³ 直接数值模拟中测出真实的次网格能量传输，发现 NRC 在三维里取走的能量是真实值的 1.9–4.9 倍。换成在线求解 EDQNM 理论的闭合后（做法有先例，没有用参考数据拟合），64³ 上能谱误差从 0.59–0.84 降到 0.11–0.16，低于动态 Smagorinsky 等四种对照；Taylor–Green 涡的耗散峰值时刻从 8.07 修正到 8.72（参考值 8.81）。32³ 上优势不完整，山丘绕流分不出高下。
- **[尺度空间传输：三维与四维的检验](docs/scale-space-transmission.md)**：把闭合的两个假设写成可证伪的论断并逐条检验。速度定律就是 Kovasznay（1948）的谱闭合，只在发展充分的湍流里成立（Λ 中位数 0.44，过渡阶段偏离一到两个数量级）；吸收层的传输公式在二维通过无参数检验、在三维不通过；一个关于三维耗散峰值提前的假说被证伪；任意维度的求解器（d = 2、3、4）通过全部验证，但 32⁴ 没有惯性区，无法检验闭合。**没有解决三维或高维湍流。**
- **[能量归还项与二维、三维速度剖面的差异](docs/return-energy.md)**：2×2 因子实验（归还开/关 × 二维/三维）否证了上一轮的猜想——把归还项对调，速度剖面逐点不变。受迫/衰减也不是原因（二维衰减照样上升）。附带发现：**关掉归还项让二维预报在 42 个样本中的 38 个变好**（t = −6.5），机制未明。
- **[自洽吸收层：一个自建理论及其否证](docs/absorbing-layer.md)**：把 Kovasznay 闭合与吸收层的稳态输运方程联立自洽求解，得到闭式衰减律 A = (1 − 2Q/3s₀)³ 和配套设计规则。三个预言全部被自己的数据否证（偏差 0.327 对线性律的 0.189；速度自洽偏差 0.745）。顺带测出实际透过率是设计值的约 8 倍，闭合系统性高估级流速度 32%。
- **[三维强迫湍流中的速度定律（未能判定）](docs/kovasznay-3d.md)**：在 64³ 的强迫湍流中测 Λ = κ。没有惯性区，Λ 在 0.2–0.4 之间，低于 0.5；它只是一个未决的迹象。128³ 没有完成。
- **[维度无关的正交无散谱基（O-SB）](docs/osb.md)**：用 Householder 反射为每个波矢构造 `k⊥` 的标准正交基，把每个模式从 `d` 个分量约化为 `d−1` 个坐标。在 `d = 2…6` 验证了基的正交性、无散性、投影幂等性和能量收支；约化求解器与笛卡儿求解器在 `10⁻¹⁵` 内一致。高维算例只验证数值求解，不证明正则性。
- **[模态二次不变量格](docs/invariants.md)**：本仓库自己的结果。用 BigInt 精确线性代数确定截断系统的逐模态二次不变量空间：**d = 2 恰好二维**（能量 + 拟能），**d = 3…6 恰好一维**（只有能量）。这解释了二维正则性论证为何无法推广——它需要的第二个不变量在高维以线性代数方式不存在。每个结果都在未参与采样的独立场上精确验证。
- **[精确算术证书：Galerkin 截断的高维 Navier–Stokes 方程与维度提升](docs/certificates.md)**：新写的 BigInt 精确证书工具（无舍入）。d = 2–6 的能量产生率精确为 0；H¹ 范数只在 d = 2 守恒；螺旋度只在 d = 3 守恒。低维解可逐字提升为高维解（数值核对到 10⁻¹⁶），故高维问题至少和低维一样难。**没有证明任何维度的正则性。**
- **[三维：壁面与地形上的验证](docs/three-d-terrain.md)**：新写的三维求解器用体积惩罚法处理壁面和山丘。能量恒等式在舍入误差内成立；边界一阶收敛；Taylor–Green 涡 128³ 的耗散峰值与文献相差 3%。自适应闭合既没有过度耗散也没有让能量堆积，但只在部分算例里降低了流场的误差，也不比调好的固定超黏性更准。三维的证据比二维弱。

### 第二组独立实验

同一批问题另有一组独立实现与数据，结论不完全相同，一并保留以便对照：

- [AFSC 分辨率与 Reynolds 扫描](docs/afsc-sweep.md)：512² 统计稳态时间平均，斜率 −3.69 ± 0.02（2.8 个倍频程），Kraichnan 振幅 A = 3.83；双平衡在 512² 上能量只有 DNS 的三分之一；由通量决定 A 与 α 的闭合在七组算例中 α 落在 0.64–0.81，能量与 DNS 相差不超过 13%，但拟能偏高 5%–58%。
- [三维求解器验证](docs/threed-validation.md)：另一套伪谱三维求解器，精确解复现到 10⁻¹⁴、散度 10⁻¹⁸；32³ 的 Taylor–Green 闭合对照是负面结果（三种闭合都过度耗散，自适应 α 顶到上限）；渠道与山丘算例未积分到定常，相关数字在文档中标为不可用。

## 不能做什么

- **没有完美解决湍流。** 三维 Navier–Stokes 方程解的光滑性属于千禧年问题，这里不涉及。网格丢掉的信息也无法靠闭合找回。
- **三维只做到 128³。** 壁面和地形上的检验见[三维验证](docs/three-d-terrain.md)，规模远小于实际应用，也没有分层和旋转。
- **不能用于业务预报。** 程序不接入实况资料，不提供颠簸或晴空湍流预报。

方法没有经过同行评审。

## 运行

需要 Node.js 20.9 或更高版本。

```sh
npm ci
npm run dev     # 打开 http://localhost:3000
npm test        # 回归测试
```

页面在浏览器里同时计算直接数值模拟、一种对照闭合和 NRC，不需要数据库或后端服务。

## 在自己的程序中使用

`src/lib/turbulence` 没有外部依赖，可以整个目录拷走：

```ts
import { NonReflectingClosure } from './src/lib/turbulence/closures';
import { VorticitySolver, randomVorticity } from './src/lib/turbulence/solver';

const K = 63;
const model = new VorticitySolver({
  flow: { viscosity: 1e-4, drag: 0.1, beta: 0, forcing: { wavenumber: 4, amplitude: 1 } },
  n: 128,
  K,
  closure: new NonReflectingClosure(K),
});
model.setState(randomVorticity(1, K, 4, 1));
model.advance(1);
```

状态是按 |k| 排序的涡度谱系数，与网格场的互换见 `spectral.ts` 中的 `SpectralGrid`。

## 目录

| 路径 | 内容 |
|---|---|
| `src/lib/turbulence/` | 二维、三维与任意维谱求解器，NRC、AFSC-F 与对照闭合，精确证书引擎 |
| `src/modules/turbulence/` | 交互页面与检验结果数据 |
| `scripts/turbulence-regression.ts` | 回归测试：守恒性、收敛性、命题与预报技巧 |
| `scripts/turbulence-benchmark.ts` | 生成真值、评分、敏感性与稳定性分析 |
| `scripts/afsc-sweep.ts` | 第二组：AFSC 分辨率与 Reynolds 扫描 |
| `scripts/threed-validation.ts` | 第二组：三维精确解、恒等式与闭合对照 |
| `src/lib/threed/` | 第二组：三维伪谱求解器与体积罚方法 |
| `data/afsc/`, `data/threed/` | 第二组的结果数据 |
| `scripts/afsc-study.ts` | AFSC 研究：扫描、统计稳态对比、预报检验 |
| `scripts/three-d.ts` | 三维验证：恒等式、壁面精确解、山丘绕流、Taylor–Green 涡 |
| `scripts/higher-d.ts` | 任意维度求解器的验证与四维算例 |
| `scripts/subgrid-3d.ts`、`scripts/edqnm-3d.ts` | 三维真实次网格传输、闭合评分与 EDQNM 理论 |
| `scripts/subgrid-report.py` | 由 `results/subgrid/` 生成 `docs/subgrid-3d.md` 的表格 |
| `scripts/speed-law.ts`、`scripts/transmission.ts` | 速度定律与吸收层传输公式的检验 |
| `scripts/basis-solver.ts`、`scripts/osb-report.py` | O-SB 验证、高维算例与报告 |
| `scripts/invariants.ts` | 不变量空间的精确计算 |
| `scripts/certify.ts` | 精确整数证书、维度提升核对、五维/六维运行 |
| `scripts/absorbing-layer.ts` | 自洽吸收层的三预言检验 |
| `scripts/return-energy.ts` | 归还项的 2×2 因子实验与预报消融 |
| `docs/turbulence.md` | 二维 NRC：推导、检验结果、限制与复现步骤 |
| `docs/afsc.md` | AFSC 的完善：惯性区、Reynolds 数扫描、基准对比、通量闭合 |
| `docs/three-d-terrain.md` | 三维壁面与地形上的验证（第一组） |
| `docs/three-dimensional.md` | 三维验证（第二组，另一套求解器） |
| `docs/subgrid-3d.md` | 三维次网格传输的测量、诊断与修正 |
| `docs/scale-space-transmission.md` | 速度定律、传输公式与四维：检验与否定结果 |
| `docs/kovasznay-3d.md` | 三维强迫湍流中的速度定律：未能判定的检验 |
| `docs/certificates.md` | 精确算术证书与维度提升 |
| `docs/invariants.md` | 模态二次不变量格的精确确定 |
| `docs/absorbing-layer.md` | 自洽吸收层：推导、检验与否证 |
| `docs/return-energy.md` | 能量归还项与二维/三维速度剖面的差异 |
| `docs/HANDOFF.md` | 交接说明：待办、命令、耗时估算与已知的坑 |
| `docs/osb.md` | 维度无关的正交无散谱基与约化坐标求解器 |
| `data/dns/` | 检验用的二维直接数值模拟：初值与 512² 涡度记录 |
| `data/3d/` | 128³ 山丘绕流参考解 |
| `data/4d/` | 32⁴ 四维参考解 |
| `results/` | 扩展研究的原始结果 |
