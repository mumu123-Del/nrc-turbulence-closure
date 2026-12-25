"use client";

import { useEffect, useRef, useState } from "react";

type Frame = { label: string; bands: (number | null)[][][]; height: number[][] };
type Scene = { id: string; name: string; region: string; frames: Frame[] };

const NAMES = ["0.47", "0.64", "0.86", "1.37", "1.6", "2.2", "3.9", "6.2", "6.9", "7.3", "8.4", "9.6", "10.3", "11.2", "12.3", "13.3"];

function drawBand(cv: HTMLCanvasElement, data: (number | null)[][], b: number) {
  const g = cv.getContext("2d")!;
  const flat = data.flat().filter((v): v is number => v !== null);
  const lo = Math.min(...flat), hi = Math.max(...flat);
  const s = cv.width / 32;
  g.fillStyle = "#1e293b";
  g.fillRect(0, 0, cv.width, cv.height);
  data.forEach((row, r) =>
    row.forEach((v, c) => {
      if (v === null) return;
      let t = (v - lo) / (hi - lo || 1);
      if (b >= 6) t = 1 - t; // thermal bands: cold cloud tops bright
      const k = Math.round(t * 255);
      g.fillStyle = `rgb(${k},${k},${k})`;
      g.fillRect(c * s, r * s, s + 1, s + 1);
    }),
  );
  g.strokeStyle = "#f43f5e";
  g.strokeRect(14 * s, 14 * s, 4 * s, 4 * s);
}

function drawSurface(cv: HTMLCanvasElement, h: number[][], angle: number, tilt: number) {
  const g = cv.getContext("2d")!;
  g.clearRect(0, 0, cv.width, cv.height);
  const cos = Math.cos(angle), sin = Math.sin(angle);
  const project = (c: number, r: number, z: number) => {
    const X = c - 15.5, Y = r - 15.5;
    const u = X * cos - Y * sin, v = X * sin + Y * cos;
    return [cv.width / 2 + u * 9, cv.height * 0.66 + v * 9 * tilt - z * 9 * (1 - tilt * 0.5), v] as const;
  };
  const quads: { depth: number; pts: (readonly [number, number, number])[]; z: number }[] = [];
  for (let r = 0; r < 31; r++)
    for (let c = 0; c < 31; c++) {
      const pts = [[c, r], [c + 1, r], [c + 1, r + 1], [c, r + 1]].map(([i, j]) => project(i, j, h[j][i]));
      quads.push({ depth: pts.reduce((s, p) => s + p[2], 0), pts, z: (h[r][c] + h[r + 1][c + 1]) / 2 });
    }
  quads.sort((a, b) => a.depth - b.depth);
  for (const q of quads) {
    g.beginPath();
    q.pts.forEach((p, i) => (i ? g.lineTo(p[0], p[1]) : g.moveTo(p[0], p[1])));
    g.closePath();
    g.fillStyle = q.z < 0.5 ? "#0f3b57" : `hsl(${210 - Math.min(q.z, 15) * 12}, 75%, ${35 + q.z * 3}%)`;
    g.fill();
    g.strokeStyle = "rgba(148,163,184,.18)";
    g.stroke();
  }
}

export default function Scene3D() {
  const [scenes, setScenes] = useState<Scene[]>([]);
  const [failed, setFailed] = useState(false);
  const [n, setN] = useState(0);
  const [band, setBand] = useState(12);
  const [frame, setFrame] = useState(1);
  const [play, setPlay] = useState(true);
  const [angle, setAngle] = useState(0.6);
  const [tilt, setTilt] = useState(0.55);
  const flat = useRef<HTMLCanvasElement>(null);
  const surf = useRef<HTMLCanvasElement>(null);

  useEffect(() => {
    fetch("/data/scenes.json").then((r) => r.json()).then(setScenes).catch(() => setFailed(true));
  }, []);
  useEffect(() => {
    if (!play) return;
    const t = setInterval(() => setFrame((f) => 1 - f), 900);
    return () => clearInterval(t);
  }, [play]);

  const scene = scenes[n];
  const fr = scene?.frames[frame];
  const available = fr?.bands[band].some((row) => row.some((v) => v !== null));
  useEffect(() => {
    if (fr && flat.current) drawBand(flat.current, fr.bands[band], band);
    if (fr && surf.current) drawSurface(surf.current, fr.height, angle, tilt);
  }, [fr, band, angle, tilt]);

  if (failed) return <p className="text-rose-300">卫星场景加载失败。</p>;
  if (!scene || !fr) return <p className="text-slate-400">卫星场景加载中…</p>;

  return (
    <div className="rounded-xl border border-slate-800 bg-slate-900/60 p-4">
      <div className="mb-3 flex flex-wrap items-center gap-2 text-sm">
        <select aria-label="场景" value={n} onChange={(e) => setN(Number(e.target.value))} className="max-w-full rounded bg-slate-800 px-2 py-1">
          {scenes.map((s, i) => <option key={i} value={i}>{s.region === "us" ? "GOES-19" : "Himawari-9"} · {s.name} · {s.frames[1].label}</option>)}
        </select>
        <button onClick={() => setPlay(!play)} className="rounded bg-slate-800 px-3 py-1">{play ? "暂停动画" : "播放动画"}</button>
        <span className="text-slate-400">当前帧：{fr.label}</span>
      </div>
      <div className="mb-3 flex flex-wrap gap-1">
        {NAMES.map((w, i) => (
          <button key={w} onClick={() => setBand(i)} className={`rounded px-2 py-0.5 text-xs ${band === i ? "bg-sky-600" : "bg-slate-800"}`}>
            {w}µm
          </button>
        ))}
      </div>
      <div className="grid gap-4 md:grid-cols-2">
        <div>
          <canvas ref={flat} width={384} height={384} className="w-full max-w-md rounded" />
          <p className="mt-1 text-xs text-slate-400">
            B{String(band + 1).padStart(2, "0")}（约 64 km 见方，红框为站点）{!available && "：该卫星此波段未采集"}
          </p>
        </div>
        <div>
          <canvas ref={surf} width={420} height={320} className="w-full rounded bg-slate-950" />
          <label className="mt-2 flex items-center gap-2 text-xs">旋转<input type="range" min={-3.14} max={3.14} step={0.05} value={angle} onChange={(e) => setAngle(Number(e.target.value))} className="flex-1" /></label>
          <label className="flex items-center gap-2 text-xs">俯角<input type="range" min={0.2} max={0.95} step={0.05} value={tilt} onChange={(e) => setTilt(Number(e.target.value))} className="flex-1" /></label>
          <p className="text-xs text-slate-400">三维云顶高度（上一轮立体几何监督网络的推理结果；高度放大显示，非实测）。</p>
        </div>
      </div>
    </div>
  );
}
