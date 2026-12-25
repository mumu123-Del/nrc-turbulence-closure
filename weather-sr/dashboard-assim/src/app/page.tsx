import Lab from "@/components/Lab";
import { getScores, splits } from "@/lib/results";

export const dynamic = "force-dynamic";

const SPLITS: [string, string, string][] = [
  ["hyb_sasia", "南亚/西亚", "第二轮 · 新确认区域"],
  ["hyb_tropam", "热带美洲", "第二轮 · 新确认区域"],
  ["hyb_main", "全球随机留出站", "第二轮 · 复跑"],
  ["namerica", "北美", "确认区域"],
  ["eastasia", "东亚", "确认区域"],
  ["main", "全球随机留出站", "主检验"],
  ["southern", "南半球", "开发区域"],
  ["europe", "欧洲", "开发区域"],
];
const METHODS: Record<string, string> = {
  wn2_lapse: "WN2 + 海拔订正",
  geo: "静态查询头（WN3 做法的小型替身）",
  oceq: "邻站注意力头（上一轮）",
  oceq_aug: "注意力头 + 稀疏增广",
  da: "DA-OCEQ（本轮）",
  da_nogate: "DA-OCEQ 去掉门控（消融）",
  hybrid: "混合头：注意力 + 最优插值 + 增广",
  oceq_own: "注意力头 + 本站历史",
  da_own: "DA-OCEQ + 本站历史",
};
const LEADS = [6, 24, 72, 120];

const crpsAll = (s: string, m: string) => (splits[s].scores[m] as unknown as { crps_all: number }).crps_all;

function verdicts() {
  const conf = ["namerica", "eastasia"];
  const list = [
    {
      id: "H1",
      text: "确认区域上同化头相对静态头不变差（95% 区间下界 > −0.5%）",
      checks: conf.flatMap((s) => LEADS.map((l) => splits[s].reductions.da_vs_geo[l][1] > -0.5)),
    },
    {
      id: "H2",
      text: "随机留出站上同化头相对注意力头不差超过 1%",
      checks: LEADS.map((l) => splits.main.reductions.da_vs_oceq[l][0] > -1),
    },
    {
      id: "H3",
      text: "确认区域上同化头优于稀疏增广注意力头",
      checks: conf.map((s) => crpsAll(s, "da") < crpsAll(s, "oceq_aug")),
    },
  ];
  const second = ["hyb_sasia", "hyb_tropam", "hyb_main"];
  if (second.every((s) => splits[s])) {
    list.push(
      {
        id: "H4",
        text: "（追加）混合头在三个划分上优于稀疏增广头",
        checks: second.map((s) => crpsAll(s, "hybrid") < crpsAll(s, "oceq_aug")),
      },
      {
        id: "H5",
        text: "（追加）稀疏增广头在两个新区域上优于静态头（区间下界 > 0）",
        checks: second.slice(0, 2).flatMap((s) => LEADS.map((l) => splits[s].reductions.oceq_aug_vs_geo[l][1] > 0)),
      },
    );
  }
  return list;
}

export default async function Home() {
  const rows = await getScores();
  return (
    <main className="mx-auto max-w-5xl space-y-8 px-5 py-10">
      <header>
        <p className="text-sm tracking-widest text-emerald-400">weather-sr · 第四轮</p>
        <h1 className="mt-2 text-3xl font-semibold text-white sm:text-4xl">把资料同化放进站点解码头</h1>
        <p className="mt-3 max-w-3xl text-slate-300">
          按 WeatherNext 3 技术报告，它的站点头以分析场和卫星图为输入，站点观测只是训练目标。这里在查询时刻用可微分最优插值同化邻站观测，
          并按“观测解释了多少方差”门控修正量：附近没有观测时，模型在结构上退回不看观测的静态头。结果如下：这个结构单独使用时输给了更简单的做法（训练时随机制造观测空白），页面如实列出。
        </p>
        <p className="mt-4 rounded-xl border border-amber-500/40 bg-amber-500/10 p-4 text-sm text-amber-100">
          这里<strong>没有证明超过 WeatherNext 3</strong>，也没有和它直接比较过。本项目只是一个解码头，底层预报是公开的
          WeatherNext 2（FGN）2022 年回报，只评 2 米气温。下面的对照都是同一份数据上自己实现的方法。
        </p>
      </header>

      <section className="card">
        <h2 className="section-title">预注册判定（每组都在对应运行前写定并推送）</h2>
        <div className="grid gap-3 sm:grid-cols-3">
          {verdicts().map((v) => {
            const pass = v.checks.every(Boolean);
            return (
              <div key={v.id} className={`rounded-xl border p-4 ${pass ? "border-emerald-500/40" : "border-rose-500/50"}`}>
                <div className={`text-lg font-semibold ${pass ? "text-emerald-300" : "text-rose-300"}`}>
                  {v.id} {pass ? "成立" : "不成立"}
                </div>
                <p className="mt-1 text-sm text-slate-300">{v.text}</p>
                <p className="mt-1 text-xs text-slate-500">{v.checks.filter(Boolean).length}/{v.checks.length} 格通过</p>
              </div>
            );
          })}
        </div>
      </section>

      <section className="card">
        <h2 className="section-title">读这些数字的方式</h2>
        <ul className="list-disc space-y-2 pl-5 text-sm leading-6 text-slate-300">
          <li>附近有观测站时（全球随机留出站），用上观测明确有益：稀疏增广头比静态头低几个百分点，时效越短越多。</li>
          <li>整片区域没有训练站时（最近站中位距离在数百到上千公里），观测增益很小且因区域而异，热带美洲甚至略为负。</li>
          <li>本轮提出的同化头守住了“不比静态头差”，但丢掉了附近观测里的一部分信息。更复杂的结构并没有赢。</li>
        </ul>
      </section>

      <section className="card">
        <h2 className="section-title">留出站成绩：公平 CRPS（K，越低越好）</h2>
        <div className="space-y-6">
          {SPLITS.filter(([key]) => splits[key]).map(([key, title, kind]) => {
            const mine = rows.filter((r) => r.split === key);
            const [pair, pairLabel] = !splits[key].reductions.da_vs_geo
              ? ["oceq_aug_vs_geo", "稀疏增广头"]
              : ["da_vs_geo", "DA-OCEQ "];
            const best = LEADS.map((l) => Math.min(...mine.filter((r) => r.lead === l).map((r) => r.crps)));
            return (
              <div key={key} className="overflow-x-auto">
                <h3 className="mb-2 text-sm font-medium text-slate-200">
                  {title} <span className="text-slate-500">· {kind} · {splits[key].unseen_stations} 站，
                    最近训练站中位距离 {splits[key].median_nearest_km.toFixed(0)} km</span>
                </h3>
                <table className="w-full min-w-[560px] text-sm tabular-nums">
                  <thead className="text-left text-xs text-slate-500">
                    <tr>
                      <th className="py-1 font-medium">方法</th>
                      {LEADS.map((l) => <th key={l} className="px-2 font-medium">{l} h</th>)}
                    </tr>
                  </thead>
                  <tbody>
                    {Object.entries(METHODS).filter(([m]) => mine.some((r) => r.method === m)).map(([m, label]) => (
                      <tr key={m} className={`border-t border-slate-800 ${m === "da" || m === "hybrid" ? "text-emerald-200" : "text-slate-300"}`}>
                        <td className="py-1.5 pr-2">{label}</td>
                        {LEADS.map((l, i) => {
                          const row = mine.find((r) => r.method === m && r.lead === l);
                          return (
                            <td key={l} className={`px-2 ${row && row.crps === best[i] ? "font-semibold underline" : ""}`}>
                              {row?.crps.toFixed(3) ?? "—"}
                            </td>
                          );
                        })}
                      </tr>
                    ))}
                  </tbody>
                </table>
                <p className="mt-1 text-xs text-slate-500">
                  {pairLabel}相对静态头 CRPS 降低：
                  {LEADS.map((l) => {
                    const [c, lo, hi] = splits[key].reductions[pair][l];
                    return ` ${l}h ${c.toFixed(1)}% [${lo.toFixed(1)}, ${hi.toFixed(1)}]；`;
                  })}
                </p>
              </div>
            );
          })}
        </div>
      </section>

      <section className="card">
        <h2 className="section-title">在线推理：任选留出站，亲手制造观测空白</h2>
        <p className="mb-4 text-sm text-slate-400">服务端用 TypeScript 重新实现了最优插值与两个小网络，权重来自主检验的第一个种子。这里运行的是同化头，用来直观展示“无观测即退回静态头”的结构性质；它在随机留出站上的整体精度低于稀疏增广头。</p>
        <Lab />
      </section>
    </main>
  );
}
