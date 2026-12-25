import FieldViewer from "@/components/FieldViewer";
import ForecastBoard, { FORECAST_METHODS } from "@/components/ForecastBoard";
import ScoreBoard from "@/components/ScoreBoard";
import { METHODS, REGIONS, VARIABLES } from "@/components/labels";
import dressing from "@/data/dressing.json";
import advanced from "@/data/advanced.json";
import era5 from "@/data/fgn_era5.json";
import t0 from "@/data/fgn_t0.json";
import metrics from "@/data/metrics.json";
import { getForecastScores } from "@/lib/forecast";
import { getScores } from "@/lib/results";

export const dynamic = "force-dynamic";

type Interval = { change: number[]; low: number[]; high: number[] };

const COMPARISONS: [string, string][] = [
  ["cons vs plain", "守恒投影"],
  ["cons_dtr vs cons", "地形响应头"],
  ["cons_prior vs cons", "解析先验"],
  ["full vs cons_prior", "先验之上再加地形响应"],
  ["full vs pixel_regression", "完整网络 对比 逐格点回归"],
  ["ensemble_transfer vs cons_dtr", "集合均值 对比 单值网络"],
];

function Cell({ change, low, high }: { change: number; low: number; high: number }) {
  const tone = high < 0 ? "text-emerald-300" : low > 0 ? "text-rose-300" : "text-slate-500";
  return (
    <td className={`px-2 py-1.5 ${tone}`}>
      {(100 * change).toFixed(1)}% [{(100 * low).toFixed(1)}, {(100 * high).toFixed(1)}]
    </td>
  );
}

function IntervalTable({ rows }: { rows: { label: string; value: Interval }[] }) {
  return (
    <div className="overflow-x-auto">
      <table className="w-full min-w-[700px] text-xs tabular-nums">
        <thead className="text-left text-slate-500">
          <tr>
            <th className="py-1 font-medium">对比（CRPS 相对变化，95% 区间）</th>
            {Object.values(VARIABLES).map((v) => (
              <th key={v.label} className="px-2 font-medium">{v.label}</th>
            ))}
          </tr>
        </thead>
        <tbody>
          {rows.map(({ label, value }) => (
            <tr key={label} className="border-t border-slate-800">
              <td className="py-1.5 pr-2 text-slate-300">{label}</td>
              {value.change.map((c, i) => (
                <Cell key={i} change={c} low={value.low[i]} high={value.high[i]} />
              ))}
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  );
}

export default async function HomePage() {
  const scores = await getScores();
  const forecasts = await getForecastScores();
  const calibrationRows = [t0, era5].map((report) => ({
    truth: report.truth === "t0" ? "真值：HRES 分析场" : "真值：ERA5",
    rows: Object.entries(report.regions).flatMap(([region, r]) =>
      Object.entries(r.vs_fgn as Record<string, Interval>).map(([method, value]) => ({
        label: `${REGIONS[region]} · ${FORECAST_METHODS.calibration[method]}`,
        value,
      })),
    ),
  }));
  const advancedRows = Object.entries(advanced.regions).flatMap(([region, r]) => [
    { label: `${REGIONS[region]} · SEC 投影 对比 方块投影`, value: r._vs.sec_vs_block as Interval },
    { label: `${REGIONS[region]} · 本框架 对比 FGN 配方`, value: r._vs.ours_vs_fgn_style as Interval },
  ]);
  const significance = metrics.significance as Record<string, Record<string, Interval>>;

  const baseline = dressing as Record<string, Record<string, { ensemble: string; gaussian_crps: number[] }>>;
  const regions = metrics.regions as Record<string, Record<string, { crps: number[] }>>;

  return (
    <main className="mx-auto max-w-5xl space-y-8 px-5 py-10">
      <header>
        <p className="text-sm tracking-widest text-sky-400">NCTE · 守恒地形响应集合降尺度与预报校准</p>
        <h1 className="mt-2 text-3xl font-semibold text-white sm:text-4xl">气象超分辨率与 WeatherNext 2 真实预报检验</h1>
        <p className="mt-3 max-w-3xl text-slate-300">
          用公开 ERA5 再分析资料训练（2015–2018 年，东亚），在 2020–2021 年的 {metrics.test_samples} 个独立时次和两个未参与训练的区域上检验。
          放大倍数 6 倍，变量为 {Object.values(VARIABLES).map((v) => v.label).join("、")}。
        </p>
        <p className="mt-4 rounded-xl border border-amber-500/40 bg-amber-500/10 p-4 text-sm text-amber-100">
          本项目<strong>没有</strong>超过 WeatherNext 3，也没有和它比较过（它没有公开可比的预报数据）。第二轮做的是：
          在公开的 WeatherNext 2（FGN）2022 年真实预报之上加一层后处理，以及用粗分辨率场加降尺度代替高分辨率输出。
          本项目自己不含预报动力核心。
        </p>
      </header>

      <section className="card">
        <h2 className="section-title">一、在 WeatherNext 2 真实预报上做校准</h2>
        <p className="mb-4 text-sm text-slate-400">
          WeatherNext 2 的 64 个集合成员中取 8 个（4 个独立训练的模型各取 2 个），2022 年 9–12 月 {t0.test_inits} 个起报时次。校准只用 1–8 月资料训练。
          CRPS 使用对集合大小无偏的公平版本。
        </p>
        <p className="mb-4 text-sm text-slate-400">
          注意两点：真值换成 ERA5 时气温的提升大得多，主要是在纠正 HRES 与 ERA5 两套分析之间的差异，因此以 HRES 分析场的结果为准；
          校准后的集合按 RMSE 标准偏宽（离散/误差比大于 1），虽然 CRPS 更低。
        </p>
        <ForecastBoard scores={forecasts} experiment="calibration" />
        {calibrationRows.map((block) => (
          <details key={block.truth} className="mt-4">
            <summary className="cursor-pointer text-sm text-sky-300">显著性（三个时效平均）· {block.truth}</summary>
            <div className="mt-2"><IntervalTable rows={block.rows} /></div>
          </details>
        ))}
      </section>

      <section className="card">
        <h2 className="section-title">二、粗分辨率核心 + 守恒降尺度，能省多少、亏多少</h2>
        <p className="mb-4 text-sm text-slate-400">
          把 WeatherNext 2 每个成员平均到 1.5°（格点少 36 倍，用来模拟粗分辨率预报核心），再用我们约 30 万参数的降尺度器还原到 0.25°。
          这只是模拟：真正在 1.5° 上训练和积分的预报模型，误差还会不同。
          结论是<strong>现在还不划算</strong>：以 HRES 分析场为真值时，它比原生 0.25° 差约 2–29%（气温最明显），虽然远好于双三次插值。
          以 ERA5 为真值时东亚反而略好，那是因为降尺度器本来就是在 ERA5 上训练的，不能算优势。
        </p>
        <ForecastBoard scores={forecasts} experiment="chain" />
        <h3 className="mb-2 mt-6 text-sm font-medium text-slate-200">真实预报个例对比</h3>
        <FieldViewer dir="fgn" />
      </section>

      <section className="card">
        <h2 className="section-title">三、新组件消融（2020–2021，{advanced.test_times} 个时次）</h2>
        <p className="mb-4 text-sm text-slate-400">
          SEC（平滑精确守恒）投影用同一套权重和噪声直接替换原方块投影，结果是<strong>没有用</strong>：CRPS 不变，网格纹也没有减轻。“FGN 配方”是同等规模、同样数据和步数、
          只用条件噪声加逐点 CRPS 训练的对照网络，它<strong>不是</strong> WeatherNext。
        </p>
        <IntervalTable rows={advancedRows} />
        <h3 className="mb-2 mt-5 text-sm font-medium text-slate-200">集合离散度的网格纹（跨粗网格边界的跳变 / 网格内部跳变，1 为无纹理）</h3>
        <div className="overflow-x-auto">
          <table className="w-full min-w-[640px] text-sm tabular-nums">
            <tbody>
              {Object.entries(advanced.regions).flatMap(([region, r]) =>
                ([["ours_block", "方块投影"], ["ours_sec", "SEC 投影"], ["fgn_style", "FGN 配方（无守恒）"]] as const).map(([key, label]) => (
                  <tr key={region + key} className="border-t border-slate-800">
                    <td className="py-1.5 pr-2 text-slate-300">{REGIONS[region]} · {label}</td>
                    {r[key].edge_jump_ratio.map((v, i) => (
                      <td key={i} className="px-2">{Object.values(VARIABLES)[i].label} {v.toFixed(2)}</td>
                    ))}
                  </tr>
                )),
              )}
            </tbody>
          </table>
        </div>
      </section>

      <section className="card">
        <h2 className="section-title">第一轮：降尺度独立测试成绩</h2>
        <ScoreBoard scores={scores} />
      </section>

      <section className="card">
        <h2 className="section-title">各项设计是否有用（消融实验）</h2>
        <p className="mb-4 text-sm text-slate-400">
          数值为 RMSE 相对变化，负数表示前者更好；方括号是按时间分块自助抽样的 95% 区间。区间跨过 0 时以灰色显示。
          每个变体只训练了一个随机种子，区间不包含训练随机性。
        </p>
        <div className="space-y-6">
          {Object.entries(significance).map(([region, pairs]) => (
            <div key={region} className="overflow-x-auto">
              <h3 className="mb-2 text-sm font-medium text-slate-200">{REGIONS[region]}</h3>
              <table className="w-full min-w-[680px] text-xs tabular-nums">
                <thead className="text-left text-slate-500">
                  <tr>
                    <th className="py-1 font-medium">对比</th>
                    {Object.values(VARIABLES).map((v) => (
                      <th key={v.label} className="px-2 font-medium">{v.label}</th>
                    ))}
                  </tr>
                </thead>
                <tbody>
                  {COMPARISONS.filter(([k]) => pairs[k]).map(([key, label]) => (
                    <tr key={key} className="border-t border-slate-800">
                      <td className="py-1.5 pr-2 text-slate-300" title={key.split(" vs ").map((m) => METHODS[m]).join(" 对比 ")}>{label}</td>
                      {pairs[key].change.map((c, i) => {
                        const { low, high } = pairs[key];
                        const tone = high[i] < 0 ? "text-emerald-300" : low[i] > 0 ? "text-rose-300" : "text-slate-500";
                        return (
                          <td key={i} className={`px-2 ${tone}`}>
                            {(100 * c).toFixed(1)}% [{(100 * low[i]).toFixed(1)}, {(100 * high[i]).toFixed(1)}]
                          </td>
                        );
                      })}
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          ))}
        </div>
      </section>

      <section className="card">
        <h2 className="section-title">集合是否胜过简单的误差估计？</h2>
        <p className="mb-4 text-sm text-slate-400">
          对照基线是“单值网络 + 高斯误差”，标准差用 2019 验证年估计（东亚逐格点，新区域全局一个值）。数值为 CRPS 集合相对基线的变化，负数表示集合更好。
          在训练区域内优势很小；新区域优势较大，部分原因是那里的基线只能用全局标准差。
        </p>
        <div className="overflow-x-auto">
          <table className="w-full min-w-[640px] text-sm tabular-nums">
            <thead className="text-left text-slate-500">
              <tr>
                <th className="py-1 font-medium">区域与模型</th>
                {Object.values(VARIABLES).map((v) => (
                  <th key={v.label} className="px-2 font-medium">{v.label}</th>
                ))}
              </tr>
            </thead>
            <tbody>
              {Object.entries(baseline).flatMap(([region, models]) =>
                Object.entries(models).map(([det, b]) => (
                  <tr key={region + det} className="border-t border-slate-800">
                    <td className="py-1.5 pr-2 text-slate-300">{REGIONS[region]} · {METHODS[b.ensemble]}</td>
                    {b.gaussian_crps.map((g, i) => {
                      const change = 100 * (regions[region][b.ensemble].crps[i] / g - 1);
                      return (
                        <td key={i} className={`px-2 ${change < 0 ? "text-emerald-300" : "text-rose-300"}`}>{change.toFixed(1)}%</td>
                      );
                    })}
                  </tr>
                )),
              )}
            </tbody>
          </table>
        </div>
      </section>

      <section className="card">
        <h2 className="section-title">第一轮超分辨率样例（ERA5）</h2>
        <FieldViewer />
      </section>

      <section className="card">
        <h2 className="section-title">局限</h2>
        <ul className="list-disc space-y-1 pl-5 text-sm text-slate-400">
          <li>输入是真值平均出的粗场；接到真实预报模式输出上的效果没有测过。</li>
          <li>第一轮集合均值的 RMSE 比同结构的单值网络高约 0–5%；单值网络在求均值误差上仍更好。</li>
          <li>集合离散度带 1.5° 网格纹。换成 SEC 投影后依然存在（见第三节），它可能是块均值约束本身的性质。</li>
          <li>WeatherNext 2 实验只用了 64 个成员中的 8 个、4 个近地面变量、3 个区域、一年资料，检验的是格点分析场而不是站点观测。</li>
          <li>网络约 30 万参数，每个变体一个随机种子，4 个变量，没有降水。</li>
        </ul>
      </section>

      <footer className="pb-6 text-xs text-slate-500">
        数据：ERA5 与 HRES（ECMWF / Copernicus）；WeatherNext 2 预报 © Google LLC，CC BY 4.0；均经 WeatherBench2 公开存储读取。成绩接口：<a className="underline" href="/api/results">/api/results</a>
      </footer>
    </main>
  );
}
