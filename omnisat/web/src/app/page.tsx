import { readFile } from "node:fs/promises";
import path from "node:path";
import Explorer from "@/components/Explorer";
import Scene3D from "@/components/Scene3D";
import { Hypotheses, ScoreTables, pct } from "@/components/Scores";
import Verify from "@/components/Verify";
import type { Results } from "@/lib/types";

export const dynamic = "force-dynamic";

const FRAMEWORK: [string, string, string][] = [
  ["任务", "全球概率天气预报，15 天（中间时次 48 h）", "只在 WN3 之上订正站点 2 m 气温，+1–24 h"],
  ["空间范围", "全球任意点；地面场 0.05°–0.1°，高空 0.25°", "217 个机场站（美国、东亚）"],
  ["输入", "ECMWF 分析场 + 近 12 帧静止卫星拼图", "WN3 输出 + t0 站点观测 + GOES/Himawari 16 波段 + GEFS 气溶胶 + Sentinel-2/Landsat"],
  ["结构", "FGN 网格 Transformer，64 成员", "小型多模态网络 + 跨站图注意力，五个分位数"],
  ["能否独立运行", "能", "不能，离开 WN3 底座即无法工作"],
];

function Section({ title, children }: { title: string; children: React.ReactNode }) {
  return (
    <section className="space-y-3">
      <h2 className="text-xl font-bold">{title}</h2>
      {children}
    </section>
  );
}

export default async function Home() {
  const r = JSON.parse(await readFile(path.join(process.cwd(), "data", "results.json"), "utf8")) as Results;
  const fix = JSON.parse(await readFile(path.join(process.cwd(), "data", "posthoc_unseen.json"), "utf8")) as {
    crps_fixed: number;
    crps_omni2: number;
  };
  const k = r.r2.tracks.known;
  const u = r.r2.tracks.unseen;
  const cards: [string, string, string][] = [
    ["已知站 +1 h", pct(k.lead1.omni2.crps, k.lead1.wn3.crps), "CRPS 相对 WN3"],
    ["已知站 四时效合并", pct(k.all.omni2.crps, k.all.wn3.crps), "CRPS 相对 WN3"],
    ["留出站 四时效合并", pct(u.all.omni2.crps, u.all.wn3.crps), "CRPS 相对 WN3"],
    ["检验起报时次", String(r.r1.n_inits.test), "2026-11-12 至 12-20"],
  ];
  const d = r.dsd;
  return (
    <main className="min-h-screen bg-slate-950 text-slate-100">
      <div className="mx-auto max-w-6xl space-y-10 px-4 py-8">
        <header className="space-y-4">
          <p className="text-sm uppercase tracking-widest text-sky-400">OMNI-2 · 同站点、同起报、同指标</p>
          <h1 className="text-3xl font-bold md:text-4xl">在 WeatherNext 3 之上做多源同化，能好多少？</h1>
          <p className="max-w-3xl rounded-lg border border-amber-700 bg-amber-950/50 p-3 text-sm text-amber-200">
            先说范围：本项目<b>没有</b>、也无法证明“整体框架优于 WeatherNext 3”。WN3 是全球模型；这里是以它为底座的站点后处理，
            优势主要来自起报时刻的站点观测。下面的数字只对 2 米气温、这些站点和这段时间成立。
          </p>
          <div className="grid grid-cols-2 gap-3 md:grid-cols-4">
            {cards.map(([t, v, s]) => (
              <div key={t} className="rounded-xl border border-slate-800 bg-slate-900 p-4">
                <p className="text-sm text-slate-400">{t}</p>
                <p className={`text-3xl font-bold ${v.startsWith("+") ? "text-rose-300" : "text-emerald-300"}`}>{v}</p>
                <p className="text-xs text-slate-500">{s}</p>
              </div>
            ))}
          </div>
        </header>

        <Section title="检验期评分"><ScoreTables r={r} /></Section>
        <Section title="预注册假设（包括没成立的）">
          <Hypotheses r={r} />
          <ul className="list-disc space-y-1 rounded-xl border border-amber-800 bg-amber-950/30 py-3 pl-8 pr-4 text-sm text-amber-100">
            <li>留出站（从不使用自身观测）上 OMNI-2 仍然<b>不如</b> WN3：{u.all.omni2.crps.toFixed(3)} 对 {u.all.wn3.crps.toFixed(3)}。没有观测锚点时，应直接用 WN3。</li>
            <li>卫星多波段对气温订正没有带来增益（去掉后已知站反而略好）；气溶胶与 Sentinel/Landsat 的作用不显著。</li>
            <li>H10 留出站一栏的 0 是实现 bug（周边站误差没有传进订正）。事后按原意修复：CRPS {fix.crps_fixed.toFixed(4)} 对 {fix.crps_omni2.toFixed(4)}，结论不变。</li>
          </ul>
        </Section>
        <Section title="逐站预报浏览"><Explorer /></Section>
        <Section title="卫星多波段与三维云高"><Scene3D /></Section>

        {d && (
          <Section title="雨滴谱（NOAA PSL Parsivel × GOES-18，独立检验 2025 年 1–3 月）">
            <div className="grid gap-3 md:grid-cols-2">
              {([["16 个波段", d.all16], ["仅 10.3 µm", d.ir103]] as const).map(([n, s]) => (
                <div key={n} className="rounded-xl border border-slate-800 bg-slate-900/60 p-4 text-sm">
                  <h3 className="font-semibold text-sky-300">{n}</h3>
                  <p>判雨 AUC：{s.auc.toFixed(3)}（n={s.n}）</p>
                  <p>雨滴质量加权直径 Dm 误差 {s.Dm_mm.mae.toFixed(3)} mm（气候值 {s.Dm_mm.mae_climatology.toFixed(3)}）</p>
                  <p>log10 Nw 误差 {s.log10Nw.mae.toFixed(3)}（气候值 {s.log10Nw.mae_climatology.toFixed(3)}）</p>
                </div>
              ))}
            </div>
            <p className="text-xs text-slate-400">只有 5 个加州站点，样本小，仅供参考。</p>
          </Section>
        )}

        <Section title="框架对比">
          <div className="overflow-x-auto rounded-xl border border-slate-800 bg-slate-900/60 p-4">
            <table className="w-full min-w-[600px] text-sm">
              <thead className="text-left text-slate-400"><tr><th /><th>WeatherNext 3</th><th>OMNI-2</th></tr></thead>
              <tbody>
                {FRAMEWORK.map(([a, b, c]) => (
                  <tr key={a} className="border-t border-slate-800 align-top">
                    <td className="py-1 pr-3 text-slate-400">{a}</td><td className="pr-3">{b}</td><td>{c}</td>
                  </tr>
                ))}
              </tbody>
            </table>
            <p className="mt-2 text-xs text-slate-500">
              WN3 信息来源：<a className="underline" href="https://arxiv.org/abs/2609.03582">arXiv:2609.03582</a>。FY4B 需注册账号，本轮未接入。
            </p>
          </div>
        </Section>

        <Section title="现场验证"><Verify /></Section>
        <footer className="border-t border-slate-800 pt-4 text-xs text-slate-500">
          代码、权重、数据与预注册：<a className="underline" href="https://github.com/mumu123-Del/nrc-turbulence-closure/tree/folk/omnisat">GitHub / omnisat</a>
        </footer>
      </div>
    </main>
  );
}
