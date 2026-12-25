"use client";

import { useCallback, useEffect, useState } from "react";

type Catalogue = {
  stations: { key: number; id: string; lat: number; lon: number; elev: number; nearestKm: number }[];
  inits: string[];
  leads: number[];
  runs: { id: number; station: string; lead: number; radiusKm: number; crpsRaw: number; crpsStatic: number; crpsDa: number }[];
};
type Result = {
  raw: number[]; static: number[]; da: number[]; obs: number; explained: number; used: number;
  nearestKm: number | null; parity: number | null; crps: { raw: number; static: number; da: number };
};

const ROWS = [
  { key: "raw", label: "WN2 原始（海拔订正）", color: "#94a3b8" },
  { key: "static", label: "静态查询头（不看观测）", color: "#fbbf24" },
  { key: "da", label: "DA-OCEQ（同化观测）", color: "#34d399" },
] as const;

const celsius = (k: number) => k - 273.15;

export default function Lab() {
  const [cat, setCat] = useState<Catalogue | null>(null);
  const [station, setStation] = useState<number | null>(null);
  const [init, setInit] = useState("");
  const [lead, setLead] = useState(24);
  const [radius, setRadius] = useState(0);
  const [result, setResult] = useState<Result | null>(null);
  const [error, setError] = useState("");

  const load = useCallback(async () => {
    const r = await fetch("/api/infer");
    if (!r.ok) throw new Error("目录读取失败");
    const data: Catalogue = await r.json();
    setCat(data);
    setStation((s) => s ?? data.stations[0]?.key ?? null);
    setInit((i) => i || data.inits[0]);
  }, []);

  useEffect(() => {
    load().catch((e: Error) => setError(e.message));
  }, [load]);

  const run = useCallback(
    async (save: boolean, signal?: AbortSignal) => {
      if (station === null || !init) return;
      const r = await fetch("/api/infer", {
        method: "POST",
        headers: { "content-type": "application/json" },
        body: JSON.stringify({ station, init, lead, radiusKm: radius, save }),
        signal,
      });
      const data = await r.json();
      setError(r.ok ? "" : data.error);
      setResult(r.ok ? data : null);
      if (save && r.ok) await load();
    },
    [station, init, lead, radius, load],
  );

  useEffect(() => {
    const controller = new AbortController();
    run(false, controller.signal).catch((e: Error) => {
      if (e.name !== "AbortError") setError(e.message);
    });
    return () => controller.abort();
  }, [run]);

  if (!cat) return <p className="text-sm text-slate-400">{error || "正在载入算例…"}</p>;

  const all = result ? [...result.raw, ...result.static, ...result.da, result.obs].map(celsius) : [0, 1];
  const lo = Math.floor(Math.min(...all) - 0.5);
  const hi = Math.ceil(Math.max(...all) + 0.5);
  const x = (k: number) => 30 + (540 * (celsius(k) - lo)) / (hi - lo);
  const field = "mt-1 w-full rounded-lg border border-slate-700 bg-slate-900 px-2 py-1.5 text-sm text-slate-100";

  return (
    <div className="space-y-4">
      <div className="grid gap-3 sm:grid-cols-3">
        <label className="text-xs text-slate-400">
          留出站（训练时从未见过）
          <select className={field} value={station ?? ""} onChange={(e) => setStation(Number(e.target.value))}>
            {cat.stations.map((s) => (
              <option key={s.key} value={s.key}>
                {s.id}（{s.lat.toFixed(1)}, {s.lon.toFixed(1)}，最近训练站 {s.nearestKm.toFixed(0)} km）
              </option>
            ))}
          </select>
        </label>
        <label className="text-xs text-slate-400">
          起报时间（UTC，2022）
          <select className={field} value={init} onChange={(e) => setInit(e.target.value)}>
            {cat.inits.map((i) => <option key={i}>{i}</option>)}
          </select>
        </label>
        <label className="text-xs text-slate-400">
          预报时效
          <select className={field} value={lead} onChange={(e) => setLead(Number(e.target.value))}>
            {cat.leads.map((l) => <option key={l} value={l}>{l} 小时</option>)}
          </select>
        </label>
      </div>
      <label className="block text-xs text-slate-400">
        制造观测空白：屏蔽 {radius} km 以内的所有邻站
        <input type="range" min={0} max={2000} step={25} value={radius}
          onChange={(e) => setRadius(Number(e.target.value))} className="mt-1 w-full accent-emerald-400" />
      </label>
      {error && <p className="rounded-lg bg-rose-500/10 p-3 text-sm text-rose-200">{error}</p>}
      {result && (
        <>
          <svg viewBox="0 0 600 150" className="w-full rounded-xl bg-slate-950" role="img" aria-label="集合成员与实测气温">
            <line x1={x(result.obs)} x2={x(result.obs)} y1={8} y2={125} stroke="#f43f5e" strokeWidth={1.5} />
            {ROWS.map((row, r) => (
              <g key={row.key}>
                <text x={10} y={24 + 40 * r} fill={row.color} fontSize={11}>{row.label}</text>
                {result[row.key].map((v, i) => (
                  <circle key={i} cx={x(v)} cy={36 + 40 * r} r={3.5} fill={row.color} opacity={0.7} />
                ))}
              </g>
            ))}
            {Array.from({ length: 6 }, (_, i) => lo + ((hi - lo) * i) / 5).map((t) => (
              <text key={t} x={x(t + 273.15)} y={143} fill="#64748b" fontSize={10} textAnchor="middle">{t.toFixed(1)}℃</text>
            ))}
          </svg>
          <div className="grid grid-cols-3 gap-3 text-center">
            {ROWS.map((row) => (
              <div key={row.key} className="rounded-xl border border-slate-800 p-3">
                <div className="text-xs text-slate-500">{row.label} · CRPS</div>
                <div className="text-xl font-semibold tabular-nums" style={{ color: row.color }}>
                  {result.crps[row.key].toFixed(2)} K
                </div>
              </div>
            ))}
          </div>
          <p className="text-xs leading-6 text-slate-400">
            红线为实测 {celsius(result.obs).toFixed(1)}℃。可用邻站 {result.used} 个
            {result.nearestKm !== null && `（最近 ${result.nearestKm.toFixed(0)} km）`}，观测解释方差 {(100 * result.explained).toFixed(1)}%。
            屏蔽范围扩大时解释方差趋于 0，绿色点会精确回到黄色点。
            {result.parity !== null && ` 与 PyTorch 导出结果的最大差异 ${result.parity.toExponential(1)} K。`}
            单个算例的 CRPS 不代表整体优劣，整体成绩见上表。
          </p>
          <button type="button" onClick={() => run(true).catch((e: Error) => setError(e.message))}
            className="rounded-lg bg-emerald-500 px-4 py-2 text-sm font-medium text-slate-950 hover:bg-emerald-400">
            保存本次推理到数据库
          </button>
        </>
      )}
      {cat.runs.length > 0 && (
        <table className="w-full text-xs tabular-nums text-slate-300">
          <thead className="text-left text-slate-500">
            <tr><th className="py-1">已保存</th><th>时效</th><th>屏蔽半径</th><th>原始</th><th>静态</th><th>同化</th></tr>
          </thead>
          <tbody>
            {cat.runs.map((r) => (
              <tr key={r.id} className="border-t border-slate-800">
                <td className="py-1">{r.station}</td><td>{r.lead} h</td><td>{r.radiusKm} km</td>
                <td>{r.crpsRaw.toFixed(2)}</td><td>{r.crpsStatic.toFixed(2)}</td><td>{r.crpsDa.toFixed(2)}</td>
              </tr>
            ))}
          </tbody>
        </table>
      )}
    </div>
  );
}
