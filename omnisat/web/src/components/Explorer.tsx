"use client";

import { useEffect, useState } from "react";

type Station = {
  idx: number; code: string; name: string; region: string; unseen: boolean;
  lat: number; lon: number; crpsWn3: number | null; crpsOmni: number | null;
};
type Row = { init: number; y: number; wn3: number[]; v1: number[]; omni2: number[] };

const W = 800;

export default function Explorer() {
  const [stations, setStations] = useState<Station[]>([]);
  const [region, setRegion] = useState("us");
  const [sel, setSel] = useState<Station | null>(null);
  const [lead, setLead] = useState(1);
  const [rows, setRows] = useState<Row[]>([]);
  const [error, setError] = useState("");
  const [hover, setHover] = useState<number | null>(null);

  useEffect(() => {
    fetch("/api/stations")
      .then(async (r) => {
        if (!r.ok) throw new Error((await r.json()).error);
        const s: Station[] = await r.json();
        setStations(s);
        setSel(s.find((x) => x.region === "us" && x.crpsOmni !== null) ?? s[0]);
      })
      .catch((e) => setError(String(e.message)));
  }, []);

  useEffect(() => {
    if (!sel) return;
    const ctl = new AbortController();
    fetch(`/api/forecasts?station=${sel.idx}&lead=${lead}`, { signal: ctl.signal })
      .then(async (r) => {
        if (!r.ok) throw new Error((await r.json()).error);
        setRows(await r.json());
        setError("");
      })
      .catch((e) => e.name !== "AbortError" && setError(String(e.message)));
    return () => ctl.abort();
  }, [sel, lead]);

  const inRegion = stations.filter((s) => s.region === region);
  const lats = inRegion.map((s) => s.lat);
  const lons = inRegion.map((s) => s.lon);
  const [a, b, c, d] = [Math.min(...lons), Math.max(...lons), Math.min(...lats), Math.max(...lats)];
  const color = (s: Station) => {
    if (s.crpsOmni === null || s.crpsWn3 === null) return "#475569";
    const g = 1 - s.crpsOmni / s.crpsWn3;
    return g > 0.15 ? "#34d399" : g > 0 ? "#38bdf8" : "#fb7185";
  };

  const vals = rows.flatMap((r) => [r.y, r.wn3[0], r.wn3[4], r.omni2[0], r.omni2[4]]);
  const lo = Math.floor(Math.min(...vals) - 1);
  const hi = Math.ceil(Math.max(...vals) + 1);
  const x = (i: number) => 40 + (i / Math.max(1, rows.length - 1)) * (W - 55);
  const y = (v: number) => 270 - ((v - lo) / (hi - lo)) * 255;
  const band = (k: "wn3" | "omni2") =>
    rows.map((r, i) => `${x(i)},${y(r[k][4])}`).join(" ") + " " +
    rows.map((r, i) => `${x(i)},${y(r[k][0])}`).reverse().join(" ");
  const line = (f: (r: Row) => number) => rows.map((r, i) => `${x(i)},${y(f(r))}`).join(" ");
  const h = hover !== null ? rows[hover] : null;

  return (
    <div className="grid gap-4 lg:grid-cols-5">
      <div className="rounded-xl border border-slate-800 bg-slate-900/60 p-4 lg:col-span-2">
        <div className="mb-2 flex gap-2 text-sm">
          {[["us", "美国"], ["asia", "东亚"]].map(([k, n]) => (
            <button key={k} onClick={() => setRegion(k)} className={`rounded px-3 py-1 ${region === k ? "bg-sky-600" : "bg-slate-800"}`}>{n}</button>
          ))}
        </div>
        <svg viewBox="0 0 400 260" className="w-full">
          {inRegion.map((s) => (
            <circle
              key={s.idx}
              cx={10 + ((s.lon - a) / (b - a || 1)) * 380}
              cy={250 - ((s.lat - c) / (d - c || 1)) * 240}
              r={sel?.idx === s.idx ? 7 : 4}
              fill={color(s)}
              stroke={sel?.idx === s.idx ? "#fff" : s.unseen ? "#fbbf24" : "none"}
              strokeWidth={1.5}
              className="cursor-pointer"
              onClick={() => setSel(s)}
            >
              <title>{s.code} {s.name}</title>
            </circle>
          ))}
        </svg>
        <p className="mt-2 text-xs text-slate-400">绿：CRPS 降低 &gt;15%；蓝：0–15%；红：变差；黄圈：留出站。点击选站。</p>
      </div>
      <div className="rounded-xl border border-slate-800 bg-slate-900/60 p-4 lg:col-span-3">
        <div className="mb-2 flex flex-wrap items-center gap-2 text-sm">
          <select
            aria-label="站点"
            value={sel?.idx ?? ""}
            onChange={(e) => setSel(stations.find((s) => s.idx === Number(e.target.value)) ?? null)}
            className="max-w-full rounded bg-slate-800 px-2 py-1"
          >
            {stations.map((s) => <option key={s.idx} value={s.idx}>{s.code} · {s.name}{s.unseen ? "（留出）" : ""}</option>)}
          </select>
          {[1, 6, 12, 24].map((l) => (
            <button key={l} onClick={() => setLead(l)} className={`rounded px-2 py-1 ${lead === l ? "bg-sky-600" : "bg-slate-800"}`}>+{l}h</button>
          ))}
        </div>
        {error && <p className="text-rose-300">{error}</p>}
        {!error && rows.length === 0 && <p className="text-slate-400">加载中或该站无检验样本…</p>}
        {rows.length > 0 && (
          <svg
            viewBox={`0 0 ${W} 290`}
            className="w-full"
            onPointerMove={(e) => {
              const box = e.currentTarget.getBoundingClientRect();
              const i = Math.round((((e.clientX - box.left) / box.width) * W - 40) / (W - 55) * (rows.length - 1));
              setHover(Math.max(0, Math.min(rows.length - 1, i)));
            }}
            onPointerLeave={() => setHover(null)}
          >
            {[0, 0.25, 0.5, 0.75, 1].map((f) => {
              const v = lo + f * (hi - lo);
              return (
                <g key={f}>
                  <line x1={40} x2={W - 15} y1={y(v)} y2={y(v)} stroke="#1e293b" />
                  <text x={2} y={y(v) + 4} fill="#64748b" fontSize={12}>{v.toFixed(0)}°</text>
                </g>
              );
            })}
            <polygon points={band("wn3")} fill="#f59e0b" opacity={0.25} />
            <polygon points={band("omni2")} fill="#38bdf8" opacity={0.3} />
            <polyline points={line((r) => r.wn3[2])} fill="none" stroke="#f59e0b" strokeWidth={1.5} />
            <polyline points={line((r) => r.omni2[2])} fill="none" stroke="#38bdf8" strokeWidth={2} />
            {rows.map((r, i) => <circle key={r.init} cx={x(i)} cy={y(r.y)} r={2.5} fill="#fff" />)}
            {hover !== null && <line x1={x(hover)} x2={x(hover)} y1={10} y2={270} stroke="#94a3b8" />}
            <text x={40} y={288} fill="#64748b" fontSize={12}>按起报时刻排列（UTC，检验期）</text>
          </svg>
        )}
        <p className="min-h-10 text-xs text-slate-300">
          <span className="text-amber-400">■ WN3 中位数与 p10–p90</span>　<span className="text-sky-400">■ OMNI-2</span>　● 实测
          {h && (
            <><br />{new Date(h.init * 1000).toISOString().slice(5, 16).replace("T", " ")} UTC：实测 {h.y.toFixed(1)}°，WN3 {h.wn3[2].toFixed(1)}°，OMNI-2 {h.omni2[2].toFixed(1)}°</>
          )}
        </p>
      </div>
    </div>
  );
}
