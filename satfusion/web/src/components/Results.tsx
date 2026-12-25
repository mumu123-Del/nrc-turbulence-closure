import data from "../../public/data/results.json";

type Stereo = {
  clear_median_abs_km: number | null; stereo_vs_acha_medae_km: number; naive_vs_acha_medae_km: number; corr_stereo_acha: number;
};
type Case = { time: string; stereo: Stereo; nowcast: Record<"30" | "60", { rmse_flow: number; rmse_persistence: number }> };

const cases = Object.entries(data.stereo.cases as unknown as Record<string, Case>);
const f = (x: number | null) => (x == null ? "—" : x.toFixed(2));

const VERDICTS = [
  ["H1 晴空零点：立体高度中位数 ≤ 1 km", "不成立（0/6）", false],
  ["H2 与 GOES-18 官方云顶高度中位差 ≤ 1.5 km", "成立（6/6）", true],
  ["H3 比单通道亮温直减率法更接近官方产品", "成立（6/6）", true],
  ["H4 光流外推 +30/+60 分钟胜过持续性", "成立（6/6）", true],
  ["H5 气溶胶平流检验（CAMS）", "未完成：接口当日额度用尽", false],
  [`H6 气溶胶平流检验（GEFS-Aerosols）`, `成立（${data.h6.wins}/${data.h6.n}，刚好压线）`, true],
] as const;

export default function Results() {
  return (
    <div className="space-y-6 text-sm">
      <section className="card">
        <h2 className="mb-2 text-lg font-semibold text-white">预注册假设与结果</h2>
        <p className="mb-3 text-slate-400">假设和阈值先提交到仓库，再运行。参数只在 2026-12-01 00:00 一个开发时次上调过。</p>
        <ul className="space-y-1">
          {VERDICTS.map(([h, v, ok]) => (
            <li key={h} className="flex flex-wrap justify-between gap-2 border-b border-slate-800 py-1">
              <span>{h}</span><span className={ok ? "text-emerald-400" : "text-amber-400"}>{v}</span>
            </li>
          ))}
        </ul>
        <p className="mt-3 text-slate-400">H1 失败意味着晴空处的立体高度偏高约 1.3–2.0 km。可能原因是红外纹理来自低层水汽和次像元云而非海面，也可能是两星配准或扫描时间差；本轮没有区分清楚。低云高度请按约 ±2 km 看待。</p>
      </section>
      <section className="card overflow-x-auto">
        <h2 className="mb-2 text-lg font-semibold text-white">逐时次数字（高度单位 km，外推为亮温 RMSE / K）</h2>
        <table className="w-full min-w-[720px] text-right [&_td]:px-2 [&_td]:py-1 [&_th]:px-2 [&_th]:py-1">
          <thead className="text-slate-400">
            <tr><th className="text-left">时次</th><th>晴空|h|</th><th>立体−官方</th><th>亮温法−官方</th><th>相关</th><th>+30 光流/持续</th><th>+60 光流/持续</th></tr>
          </thead>
          <tbody>
            {cases.map(([k, c]) => (
              <tr key={k} className="border-t border-slate-800">
                <td className="text-left">{k} · {c.time}</td>
                <td>{f(c.stereo.clear_median_abs_km)}</td>
                <td className="text-emerald-300">{f(c.stereo.stereo_vs_acha_medae_km)}</td>
                <td>{f(c.stereo.naive_vs_acha_medae_km)}</td>
                <td>{f(c.stereo.corr_stereo_acha)}</td>
                <td>{f(c.nowcast["30"].rmse_flow)} / {f(c.nowcast["30"].rmse_persistence)}</td>
                <td>{f(c.nowcast["60"].rmse_flow)} / {f(c.nowcast["60"].rmse_persistence)}</td>
              </tr>
            ))}
          </tbody>
        </table>
        <p className="mt-2 text-slate-500">A1–A4：热带 25°S–5°N；B1–B2：北太平洋 20–45°N（未参与调参）。官方产品 ACHA 本身也是红外反演，不是雷达/激光真值。</p>
      </section>
      <section className="card">
        <h2 className="mb-2 text-lg font-semibold text-white">与 WeatherNext 3 的关系</h2>
        <p className="mb-3 text-amber-300">本系统没有、也无法证明“优于 WeatherNext 3”。两者任务不同，没有可直接对比的指标。</p>
        <table className="w-full [&_td]:border-t [&_td]:border-slate-800 [&_td]:px-2 [&_td]:py-1 [&_th]:px-2 [&_th]:text-left">
          <thead><tr><th> </th><th>WeatherNext 3（公开资料）</th><th>本系统</th></tr></thead>
          <tbody>
            <tr><td>任务</td><td>全球 15 天、64 成员概率预报</td><td>区域三维观测重构与可视化；仅 1 小时内云图外推</td></tr>
            <tr><td>卫星输入</td><td>多颗静止卫星拼图（11 通道，0.1°）</td><td>两星 10.4µm 做几何立体；其余波段仅叠加显示</td></tr>
            <tr><td>地面站点</td><td>直接用站点观测训练</td><td>本界面未使用</td></tr>
            <tr><td>云顶几何高度</td><td>公开资料未列出此类立体反演输出</td><td>双星视差直接量测（中太平洋重叠区）</td></tr>
            <tr><td>气溶胶</td><td>公开变量表未列出</td><td>展示 GEFS-Aerosols 分层细粒子（他方模式产品）</td></tr>
          </tbody>
        </table>
        <p className="mt-2 text-slate-500">静止卫星立体测云高是已有技术（研究文献中早有应用），这里的贡献是一个可复现、预注册检验过的实现。</p>
      </section>
    </div>
  );
}
