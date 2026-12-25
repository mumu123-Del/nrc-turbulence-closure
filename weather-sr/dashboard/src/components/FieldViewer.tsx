"use client";

import { useEffect, useRef, useState } from "react";
import { REGIONS, VARIABLES } from "./labels";

type Meta = {
  height: number;
  width: number;
  variables: string[];
  panels: string[];
  cases: Record<string, { time: string; ranges: number[][] }>;
};

const PANEL_LABELS: Record<string, string> = {
  input: "模型输入（1.5°）",
  bicubic: "双三次插值",
  model: "模型的一个集合成员（0.25°）",
  truth: "ERA5 真值（0.25°）",
  coarse: "FGN 成员粗化到 1.5°（降尺度器的输入）",
  ours: "粗场 + 我们的守恒降尺度（0.25°）",
  native: "WeatherNext 2 原生 0.25° 同一成员",
};

// viridis-like anchor colours
const STOPS = [[68, 1, 84], [59, 82, 139], [33, 145, 140], [94, 201, 98], [253, 231, 37]];
function colour(v: number) {
  const x = (v / 255) * (STOPS.length - 1);
  const i = Math.min(Math.floor(x), STOPS.length - 2);
  return STOPS[i].map((c, k) => c + (STOPS[i + 1][k] - c) * (x - i));
}

function Panel({ data, width, height, title }: { data: Uint8Array; width: number; height: number; title: string }) {
  const ref = useRef<HTMLCanvasElement>(null);
  useEffect(() => {
    const ctx = ref.current?.getContext("2d");
    if (!ctx) return;
    const image = ctx.createImageData(width, height);
    for (let y = 0; y < height; y++) {
      for (let x = 0; x < width; x++) {
        const rgb = colour(data[(height - 1 - y) * width + x]); // rows are south to north
        image.data.set([rgb[0], rgb[1], rgb[2], 255], (y * width + x) * 4);
      }
    }
    ctx.putImageData(image, 0, 0);
  }, [data, width, height]);
  return (
    <figure>
      <canvas ref={ref} width={width} height={height} className="w-full rounded-lg [image-rendering:pixelated]" role="img" aria-label={title} />
      <figcaption className="mt-1 text-xs text-slate-400">{title}</figcaption>
    </figure>
  );
}

export default function FieldViewer({ dir = "cases" }: { dir?: string }) {
  const [meta, setMeta] = useState<Meta | null>(null);
  const [region, setRegion] = useState("eastasia");
  const [variable, setVariable] = useState(0);
  const [loaded, setLoaded] = useState<{ region: string; data: Uint8Array } | null>(null);
  const [failed, setFailed] = useState(false);

  useEffect(() => {
    fetch(`/${dir}/meta.json`).then((r) => r.json()).then(setMeta).catch(() => setFailed(true));
  }, [dir]);
  useEffect(() => {
    let active = true;
    fetch(`/${dir}/${region}.bin`)
      .then((r) => {
        if (!r.ok) throw new Error(r.statusText);
        return r.arrayBuffer();
      })
      .then((b) => active && setLoaded({ region, data: new Uint8Array(b) }))
      .catch(() => active && setFailed(true));
    return () => {
      active = false;
    };
  }, [region, dir]);

  if (failed) return <p className="text-sm text-rose-300">样例场加载失败，请刷新页面。</p>;
  const ready = meta && loaded?.region === region;
  const size = meta ? meta.height * meta.width : 0;
  const range = meta?.cases[region].ranges[variable];

  return (
    <div>
      <div className="flex flex-wrap items-center gap-3">
        <select aria-label="样例区域" value={region} onChange={(e) => setRegion(e.target.value)} className="control">
          {Object.entries(REGIONS).map(([k, v]) => (
            <option key={k} value={k}>{v}</option>
          ))}
        </select>
        <select aria-label="样例变量" value={variable} onChange={(e) => setVariable(Number(e.target.value))} className="control">
          {Object.values(VARIABLES).map((v, i) => (
            <option key={v.label} value={i}>{v.label}</option>
          ))}
        </select>
        {meta && range && (
          <span className="text-xs text-slate-500">
            {meta.cases[region].time} UTC · 色标 {range[0].toFixed(1)} 至 {range[1].toFixed(1)} {Object.values(VARIABLES)[variable].unit}
          </span>
        )}
      </div>
      {ready ? (
        <div className="mt-4 grid gap-4 sm:grid-cols-2">
          {meta.panels.map((p, i) => {
            const start = (variable * meta.panels.length + i) * size;
            return (
              <Panel key={p} title={PANEL_LABELS[p] ?? p} width={meta.width} height={meta.height} data={loaded.data.subarray(start, start + size)} />
            );
          })}
        </div>
      ) : (
        <p className="mt-4 text-sm text-slate-400">正在加载场数据…</p>
      )}
    </div>
  );
}
