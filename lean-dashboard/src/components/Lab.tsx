"use client";

import { useCallback, useEffect, useState, type FormEvent } from "react";
import type { Result, Sample } from "@/lib/ns";

type Row = {
  id: number; family: string; seed: number; ratio: number; viscosity: number;
  bound: number | null; peakWeighted: number | null; nonlinearRatio: number;
};

const names: Record<string, string> = {
  random: "随机场", "taylor-green": "Taylor–Green", shear: "剪切流（精确解）",
};
const field =
  "mt-1 w-full rounded-md border border-stone-300 bg-white px-3 py-2 text-stone-900 focus:border-teal-700 focus:outline-none";
const fmt = (x: number) => (x !== 0 && (Math.abs(x) < 1e-3 || Math.abs(x) >= 1e4) ? x.toExponential(2) : x.toFixed(3));

function Chart({ samples, bound }: { samples: Sample[]; bound: number | null }) {
  const W = 640, H = 260, L = 48, B = 28;
  const T = samples[samples.length - 1].t;
  const top = 1.1 * Math.max(bound ?? 0, ...samples.map((s) => Math.max(s.plain, s.weighted ?? 0)));
  const x = (t: number) => L + (t / T) * (W - L - 8);
  const y = (v: number) => H - B - (v / top) * (H - B - 8);
  const line = (get: (s: Sample) => number) => samples.map((s) => `${x(s.t)},${y(get(s))}`).join(" ");
  return (
    <figure>
      <svg viewBox={`0 0 ${W} ${H}`} className="w-full" role="img" aria-label="临界范数随时间变化">
        {[0, 0.25, 0.5, 0.75, 1].map((f) => (
          <g key={f}>
            <line x1={L} x2={W - 8} y1={y(f * top)} y2={y(f * top)} stroke="#e7e5e4" />
            <text x={L - 6} y={y(f * top) + 4} textAnchor="end" fontSize="11" fill="#78716c">{(f * top).toFixed(2)}</text>
            <text x={x(f * T)} y={H - 8} textAnchor="middle" fontSize="11" fill="#78716c">t={(f * T).toFixed(2)}</text>
          </g>
        ))}
        {bound !== null && <line x1={L} x2={W - 8} y1={y(bound)} y2={y(bound)} stroke="#b45309" strokeWidth="2" strokeDasharray="7 5" />}
        <polyline points={line((s) => s.plain)} fill="none" stroke="#57534e" strokeWidth="2" />
        {bound !== null && <polyline points={line((s) => s.weighted!)} fill="none" stroke="#0f766e" strokeWidth="2.5" />}
      </svg>
      <figcaption className="mt-2 flex flex-wrap gap-4 text-sm text-stone-600">
        <span><i className="mr-1 inline-block h-0.5 w-5 bg-stone-600 align-middle" />‖u(t)‖₋₁</span>
        {bound !== null && (
          <>
            <span><i className="mr-1 inline-block h-0.5 w-5 bg-teal-700 align-middle" />解析加权范数</span>
            <span><i className="mr-1 inline-block w-5 border-t-2 border-dashed border-amber-700 align-middle" />定理上界 ‖u₀‖₋₁·e^(d/8ν)</span>
          </>
        )}
      </figcaption>
    </figure>
  );
}

export default function Lab() {
  const [form, setForm] = useState({ family: "random", ratio: "1.5", viscosity: "1", seed: "7" });
  const [result, setResult] = useState<Result | null>(null);
  const [rows, setRows] = useState<Row[]>([]);
  const [error, setError] = useState("");
  const [busy, setBusy] = useState(false);

  const load = useCallback(async () => {
    const res = await fetch("/api/evaluate");
    const data = await res.json();
    if (res.ok) setRows(data.rows);
    else setError(data.error);
  }, []);
  useEffect(() => {
    load().catch(() => setError("网络错误"));
  }, [load]);

  async function submit(e: FormEvent) {
    e.preventDefault();
    setBusy(true);
    setError("");
    try {
      const res = await fetch("/api/evaluate", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify(form),
      });
      const data = await res.json();
      if (data.error) setError(data.error);
      if (data.result) setResult(data.result);
      if (data.rows) setRows(data.rows);
    } catch {
      setError("网络错误");
    } finally {
      setBusy(false);
    }
  }

  const set = (key: keyof typeof form) => (e: { target: { value: string } }) =>
    setForm({ ...form, [key]: e.target.value });

  return (
    <div className="space-y-6">
      <form onSubmit={submit} className="grid gap-4 sm:grid-cols-5 sm:items-end">
        <label className="text-sm text-stone-600">初值
          <select className={field} value={form.family} onChange={set("family")}>
            {Object.entries(names).map(([k, v]) => <option key={k} value={k}>{v}</option>)}
          </select>
        </label>
        <label className="text-sm text-stone-600">‖u₀‖₋₁ / ν
          <input className={field} type="number" step="any" min="0.001" max="20" required value={form.ratio} onChange={set("ratio")} />
        </label>
        <label className="text-sm text-stone-600">黏性 ν
          <input className={field} type="number" step="any" min="0.1" max="5" required value={form.viscosity} onChange={set("viscosity")} />
        </label>
        <label className="text-sm text-stone-600">随机种子
          <input className={field} type="number" step="1" min="1" required value={form.seed} onChange={set("seed")} />
        </label>
        <button disabled={busy} className="rounded-md bg-teal-800 px-4 py-2 font-semibold text-white hover:bg-teal-700 disabled:opacity-50">
          {busy ? "积分中…" : "运行"}
        </button>
      </form>
      {error && <p role="alert" className="text-red-700">{error}</p>}
      {result && (
        <div className="space-y-4 rounded-lg border border-stone-200 bg-white p-5">
          <p className={result.bound === null ? "font-medium text-amber-800" : "font-medium text-teal-800"}>
            {result.bound === null
              ? "超出门槛 125/47：定理对这个初值没有结论（这不表示解会爆破）。"
              : `定理适用：d = ${fmt(result.gap)}，解整体存在、唯一、光滑；t = ${fmt(result.samples.at(-1)!.t)} 时解析半径 ≥ ${fmt(result.samples.at(-1)!.radius!)}。`}
          </p>
          <Chart samples={result.samples} bound={result.bound} />
          <p className="text-sm text-stone-600">
            初值处 ‖P(u·∇u)‖₋₁ ÷ (‖u‖₋₁‖u‖₁) = {result.nonlinearRatio.toFixed(4)}，已证上界 0.376。
            曲线是 {result.modes} 个模态的 Galerkin 系统的浮点积分，仅作演示，不是证明的一部分。
          </p>
        </div>
      )}
      <div className="overflow-x-auto">
        <table className="w-full text-left text-sm">
          <thead className="text-stone-500">
            <tr>{["初值", "‖u₀‖₋₁/ν", "ν", "种子", "加权范数峰值", "上界"].map((h) => <th key={h} className="py-2 pr-4 font-medium">{h}</th>)}</tr>
          </thead>
          <tbody>
            {rows.map((r) => (
              <tr key={r.id} className="border-t border-stone-200">
                <td className="py-2 pr-4">{names[r.family] ?? r.family}</td>
                <td className="pr-4">{r.ratio}</td>
                <td className="pr-4">{r.viscosity}</td>
                <td className="pr-4">{r.seed}</td>
                <td className="pr-4">{r.peakWeighted === null ? "—" : fmt(r.peakWeighted)}</td>
                <td>{r.bound === null ? "超出门槛" : fmt(r.bound)}</td>
              </tr>
            ))}
          </tbody>
        </table>
        {!rows.length && <p className="py-3 text-sm text-stone-500">还没有运行记录。</p>}
      </div>
    </div>
  );
}
