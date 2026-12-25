"use client";

import { useEffect, useRef, useState } from "react";
import { ramp } from "@/lib/three";

type Score = { mae: number; medae?: number; bias?: number };
type Heights = Record<string, Score | number | string> & { time: string; n: number; coverage80: number };
type Data = {
  pacific: {
    cases: Heights[]; pooled_mae: Record<string, number>;
    H7: { wins: number; n: number; reduction: number; holds: boolean };
    H8: { wins: number; n: number; holds: boolean };
    H13: { coverage: number; holds: boolean };
  };
  viirs: {
    cases: Heights[]; pooled_mae: Record<string, number>;
    H9: { wins: number; n: number; holds: boolean };
    H10: { reduction: number; holds: boolean };
  };
  evolve: Record<"30" | "60", { cases: { time: string; learned: number; flow: number; persistence: number }[]; wins: number; n: number }> & { H11: boolean };
  aerosol: { wins: number; n: number; wins_persistence: number; mean_rmse: Record<"learned" | "advect" | "persistence", number>; H12: boolean };
  pacificMapTime: string;
};
type Maps = Record<string, { date: string; shape: [number, number]; now: number[]; advect: number[]; learned: number[]; truth: number[] }>;

const NAMES: Record<string, string> = {
  LUT: "单波段查找表", PIX: "多波段逐像元", M1: "单波段网络", M: "多波段网络", M_polar: "网络＋极轨订正", LUT_polar: "查找表＋极轨订正",
};
const REGIONS: Record<string, string> = { eastasia: "东亚", sahara_atlantic: "撒哈拉—大西洋", north_india: "印度北部" };
const pct = (x: number) => `${(100 * x).toFixed(1)}%`;

function Verdict({ ok, title, detail }: { ok: boolean; title: string; detail: string }) {
  return (
    <li className="flex flex-wrap justify-between gap-2 border-b border-slate-800 py-1">
      <span>{title}</span>
      <span className={ok ? "text-emerald-400" : "text-amber-400"}>{ok ? "成立" : "不成立"} · {detail}</span>
    </li>
  );
}

function Bars({ title, values, keys }: { title: string; values: Record<string, number>; keys: string[] }) {
  const max = Math.max(...keys.map((k) => values[k]));
  return (
    <div>
      <h3 className="mb-1 text-slate-300">{title}</h3>
      {keys.map((k) => (
        <div key={k} className="mb-1 flex items-center gap-2">
          <span className="w-32 shrink-0 text-xs text-slate-400">{NAMES[k] ?? k}</span>
          <div className="h-4 flex-1 rounded bg-slate-800">
            <div className={`h-4 rounded ${k.startsWith("M") && k !== "M1" ? "bg-teal-500" : "bg-amber-600"}`} style={{ width: `${(100 * values[k]) / max}%` }} />
          </div>
          <span className="w-16 text-right font-mono text-xs">{values[k].toFixed(3)}</span>
        </div>
      ))}
    </div>
  );
}

function Field({ values, shape, max, label }: { values: number[]; shape: [number, number]; max: number; label: string }) {
  const ref = useRef<HTMLCanvasElement>(null);
  useEffect(() => {
    const c = ref.current;
    if (!c) return;
    const [rows, cols] = shape;
    c.width = cols;
    c.height = rows;
    const g = c.getContext("2d")!;
    const img = g.createImageData(cols, rows);
    for (let r = 0; r < rows; r++)
      for (let q = 0; q < cols; q++) {
        const rgb = ramp(values[(rows - 1 - r) * cols + q] / max); // row 0 is the southern edge
        const i = 4 * (r * cols + q);
        img.data.set([rgb[0] * 255, rgb[1] * 255, rgb[2] * 255, 255], i);
      }
    g.putImageData(img, 0, 0);
  }, [values, shape, max]);
  return (
    <figure>
      <canvas ref={ref} className="w-full rounded-lg" aria-label={label} />
      <figcaption className="mt-1 text-center text-xs text-slate-400">{label}</figcaption>
    </figure>
  );
}

function Table({ cases, keys }: { cases: Heights[]; keys: string[] }) {
  return (
    <div className="overflow-x-auto">
      <table className="w-full min-w-[640px] text-right [&_td]:px-2 [&_td]:py-1 [&_th]:px-2">
        <thead className="text-slate-400">
          <tr>
            <th className="text-left">时次 (UTC)</th><th>像元</th>
            {keys.map((k) => <th key={k}>{NAMES[k]}</th>)}
            <th>80% 覆盖率</th>
          </tr>
        </thead>
        <tbody>
          {cases.map((c, i) => (
            <tr key={i} className="border-t border-slate-800">
              <td className="text-left">{c.time.slice(0, 16).replace("T", " ")}</td>
              <td>{c.n}</td>
              {keys.map((k) => <td key={k}>{(c[k] as Score).mae.toFixed(2)}</td>)}
              <td>{pct(c.coverage80)}</td>
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  );
}

export default function ModelResults() {
  const [data, setData] = useState<Data | null>(null);
  const [maps, setMaps] = useState<Maps | null>(null);
  const [region, setRegion] = useState("eastasia");
  const [error, setError] = useState(false);

  useEffect(() => {
    Promise.all([fetch("/data/learn/learn.json"), fetch("/data/learn/aerosol_maps.json")])
      .then(async ([a, b]) => {
        setData(await a.json());
        setMaps(await b.json());
      })
      .catch(() => setError(true));
  }, []);

  if (error) return <p className="text-amber-400">检验结果载入失败</p>;
  if (!data) return <p className="p-10 text-center text-slate-400">载入中…</p>;
  const { pacific: p, viirs: v, evolve: e, aerosol: a } = data;
  const m = maps?.[region];
  const max = m ? Math.max(0.05, ...m.truth) : 1;
  const mean = (lead: "30" | "60", k: "learned" | "flow" | "persistence") => e[lead].cases.reduce((s, c) => s + c[k], 0) / e[lead].cases.length;

  return (
    <div className="space-y-5 text-sm">
      <section className="card">
        <h2 className="mb-2 text-lg font-semibold text-white">预注册假设（阈值在运行前提交到仓库）</h2>
        <ul>
          <Verdict ok={p.H7.holds} title="H7 多波段网络优于单波段查找表（太平洋留出时次）" detail={`${p.H7.wins}/${p.H7.n} 时次，MAE 降低 ${pct(p.H7.reduction)}`} />
          <Verdict ok={p.H8.holds} title="H8 多波段优于单波段网络" detail={`${p.H8.wins}/${p.H8.n} 时次`} />
          <Verdict ok={v.H9.holds} title="H9 东亚对极轨 VIIRS 优于查找表" detail={`${v.H9.wins}/${v.H9.n} 过境`} />
          <Verdict ok={v.H10.holds} title="H10 极轨订正使 MAE 降低 ≥ 5%" detail={`降低 ${pct(v.H10.reduction)}`} />
          <Verdict ok={e.H11} title="H11 学习演化优于纯光流" detail={`+30 分 ${e["30"].wins}/${e["30"].n}，+60 分 ${e["60"].wins}/${e["60"].n}`} />
          <Verdict ok={a.H12} title="H12 细粒子气溶胶学习订正优于纯平流" detail={`${a.wins}/${a.n}；对持续性 ${a.wins_persistence}/${a.n}`} />
          <Verdict ok={p.H13.holds} title="H13 80% 区间覆盖率在 70–90%" detail={`实际 ${pct(p.H13.coverage)}`} />
        </ul>
      </section>

      <section className="card border-amber-700 text-amber-200">
        <h2 className="mb-1 font-semibold">两条不利结果（请先看）</h2>
        <p>东亚对 VIIRS：逐像元小模型（{v.pooled_mae.PIX.toFixed(2)} km）好于主模型（{v.pooled_mae.M.toFixed(2)} km），说明热带—太平洋学到的空间结构没有很好地推广到东亚。</p>
        <p>做完极轨订正后，网络（{v.pooled_mae.M_polar.toFixed(3)} km）与查找表（{v.pooled_mae.LUT_polar.toFixed(3)} km）打平：在东亚，主要增益来自极轨订正，而不是深度网络。</p>
      </section>

      <section className="card grid gap-5 md:grid-cols-2">
        <Bars title="太平洋：对立体几何高度的 MAE (km)" values={p.pooled_mae} keys={["LUT", "PIX", "M1", "M"]} />
        <Bars title="东亚：对 VIIRS 云顶高度的 MAE (km)" values={v.pooled_mae} keys={["LUT", "LUT_polar", "PIX", "M1", "M", "M_polar"]} />
      </section>

      <section className="card">
        <h2 className="mb-2 font-semibold text-white">留出时次 {data.pacificMapTime.replace("T", " ")}：几何真值与单星推断</h2>
        <div className="grid gap-3 md:grid-cols-3">
          {[["stereo", "双星立体（标签，只有纹理匹配通过处）"], ["model", "多波段网络（只用一颗星）"], ["lut", "单波段查找表"]].map(([k, label]) => (
            <figure key={k}>
              {/* eslint-disable-next-line @next/next/no-img-element */}
              <img src={`/data/learn/pac_${k}.png`} alt={label} className="w-full rounded-lg" />
              <figcaption className="mt-1 text-center text-xs text-slate-400">{label}</figcaption>
            </figure>
          ))}
        </div>
        <p className="mt-2 text-xs text-slate-500">色标 0–17 km（紫→红）；深色为晴空或无标签。</p>
      </section>

      <section className="card">
        <h2 className="mb-2 font-semibold text-white">逐时次 MAE (km) · 太平洋</h2>
        <Table cases={p.cases} keys={["LUT", "PIX", "M1", "M"]} />
        <h2 className="mt-4 mb-2 font-semibold text-white">逐过境 MAE (km) · 东亚对 NOAA-20 VIIRS</h2>
        <Table cases={v.cases} keys={["LUT", "M1", "M", "M_polar"]} />
      </section>

      <section className="card">
        <h2 className="mb-2 font-semibold text-white">云图演化外推（亮温 RMSE / K，6 个检验时次平均）</h2>
        <table className="w-full max-w-xl text-right [&_td]:px-2 [&_td]:py-1">
          <thead className="text-slate-400"><tr><th className="text-left">时效</th><th>学习演化</th><th>纯光流</th><th>持续性</th></tr></thead>
          <tbody>
            {(["30", "60"] as const).map((l) => (
              <tr key={l} className="border-t border-slate-800">
                <td className="text-left">+{l} 分钟</td>
                <td>{mean(l, "learned").toFixed(2)}</td>
                <td>{mean(l, "flow").toFixed(2)}</td>
                <td>{mean(l, "persistence").toFixed(2)}</td>
              </tr>
            ))}
          </tbody>
        </table>
      </section>

      <section className="card">
        <div className="mb-2 flex flex-wrap items-center gap-3">
          <h2 className="font-semibold text-white">细粒子气溶胶光学厚度 · 12 小时输送</h2>
          <select aria-label="区域" className="field" value={region} onChange={(ev) => setRegion(ev.target.value)}>
            {Object.entries(REGIONS).map(([k, n]) => <option key={k} value={k}>{n}</option>)}
          </select>
          <span className="text-slate-400">
            平均 RMSE：学习 {a.mean_rmse.learned.toFixed(3)} · 平流 {a.mean_rmse.advect.toFixed(3)} · 持续性 {a.mean_rmse.persistence.toFixed(3)}
          </span>
        </div>
        {m && (
          <div className="grid gap-3 sm:grid-cols-2 lg:grid-cols-4">
            <Field values={m.now} shape={m.shape} max={max} label={`${m.date} 00 UTC 初始`} />
            <Field values={m.advect} shape={m.shape} max={max} label="+12h 纯平流" />
            <Field values={m.learned} shape={m.shape} max={max} label="+12h 平流＋学习订正" />
            <Field values={m.truth} shape={m.shape} max={max} label="+12h GEFS 分析场" />
          </div>
        )}
        <p className="mt-2 text-xs text-slate-500">硫酸盐＋有机物＋黑碳。真值是同一模式的分析场，只说明能学到该模式的输送与日变化，不是对观测的检验。</p>
      </section>

      <section className="card text-slate-300">
        <h2 className="mb-2 font-semibold text-white">边界</h2>
        <ul className="list-disc space-y-1 pl-5">
          <li>没有、也无法证明“优于 WeatherNext 3”：它是全球 15 天集合预报，与这里的三维云反演没有可比指标。</li>
          <li>立体标签本身有误差（上一轮晴空零点偏高 1.3–2.0 km）；VIIRS 云高是红外反演，不是雷达或激光真值。</li>
          <li>训练与检验只覆盖 2026 年 10–12 月。</li>
          <li>Sentinel、Landsat 只在“多星波段叠加”页作静态影像；FY-4B 没有数据访问权限。三者都没有进入模型。</li>
        </ul>
      </section>
    </div>
  );
}
