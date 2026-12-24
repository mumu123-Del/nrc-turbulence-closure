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

## 不能做什么

- **没有完美解决湍流。** 三维 Navier–Stokes 方程解的光滑性属于千禧年问题，这里不涉及。网格丢掉的信息也无法靠闭合找回。
- **只在二维周期流动中检验过。** 三维、有边界、有地形或分层的流动都没有验证。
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
| `src/lib/turbulence/` | 谱求解器、NRC 与对照闭合、检验算例 |
| `src/modules/turbulence/` | 交互页面与检验结果数据 |
| `scripts/turbulence-regression.ts` | 回归测试：守恒性、收敛性、命题与预报技巧 |
| `scripts/turbulence-benchmark.ts` | 生成真值、评分、敏感性与稳定性分析 |
| `docs/turbulence.md` | 推导、检验结果、限制与复现步骤 |
| `data/dns/` | 检验用的直接数值模拟：初值与 512² 涡度记录 |
