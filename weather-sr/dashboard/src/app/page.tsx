import FieldViewer from "@/components/FieldViewer";
import ScoreBoard from "@/components/ScoreBoard";
import { METHODS, REGIONS, VARIABLES } from "@/components/labels";
import dressing from "@/data/dressing.json";
import metrics from "@/data/metrics.json";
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

export default async function HomePage() {
  const scores = await getScores();
  const significance = metrics.significance as Record<string, Record<string, Interval>>;

  const baseline = dressing as Record<string, Record<string, { ensemble: string; gaussian_crps: number[] }>>;
  const regions = metrics.regions as Record<string, Record<string, { crps: number[] }>>;

  return (
    <main className="mx-auto max-w-5xl space-y-8 px-5 py-10">
      <header>
        <p className="text-sm tracking-widest text-sky-400">NCTE · 守恒地形响应集合降尺度</p>
        <h1 className="mt-2 text-3xl font-semibold text-white sm:text-4xl">气象场超分辨率：1.5° → 0.25°</h1>
        <p className="mt-3 max-w-3xl text-slate-300">
          用公开 ERA5 再分析资料训练（2015–2018 年，东亚），在 2020–2021 年的 {metrics.test_samples} 个独立时次和两个未参与训练的区域上检验。
          放大倍数 6 倍，变量为 {Object.values(VARIABLES).map((v) => v.label).join("、")}。
        </p>
        <p className="mt-4 rounded-xl border border-amber-500/40 bg-amber-500/10 p-4 text-sm text-amber-100">
          这是降尺度研究，不是天气预报模型：输入是由真值平均得到的粗网格场。它<strong>没有</strong>与 WeatherNext 3 做过比较，
          也不能声称超过它或任何业务预报系统。
        </p>
      </header>

      <section className="card">
        <h2 className="section-title">独立测试成绩</h2>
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
        <h2 className="section-title">超分辨率样例</h2>
        <FieldViewer />
      </section>

      <section className="card">
        <h2 className="section-title">局限</h2>
        <ul className="list-disc space-y-1 pl-5 text-sm text-slate-400">
          <li>输入是真值平均出的粗场；接到真实预报模式输出上的效果没有测过。</li>
          <li>集合均值的 RMSE 比同结构的单值网络高约 0–5%；单值网络在求均值误差上仍更好。</li>
          <li>逐块守恒约束使集合离散度带有 1.5° 间隔的网格纹。</li>
          <li>网络约 30 万参数，每个变体一个随机种子，4 个变量，没有降水。</li>
        </ul>
      </section>

      <footer className="pb-6 text-xs text-slate-500">
        数据：ERA5（ECMWF / Copernicus），经 WeatherBench2 公开存储读取。成绩接口：<a className="underline" href="/api/results">/api/results</a>
      </footer>
    </main>
  );
}
