"use client";

import { useEffect, useRef, useState } from "react";
import * as THREE from "three";
import { createStage, ramp } from "@/lib/three";

type Meta = {
  box: { lat: [number, number]; lon: [number, number] };
  size: [number, number];
  frames: { time: string; file: string; measuredFraction: number; flow: { rows: number; cols: number; u: number[]; v: number[] } }[];
};
type Frame = { h: Float32Array; flag: Uint8Array; bt: Float32Array };
type Pick = { row: number; col: number };

async function loadFrame(src: string): Promise<Frame> {
  const img = new Image();
  img.src = src;
  await img.decode();
  const c = document.createElement("canvas");
  c.width = img.width;
  c.height = img.height;
  const g = c.getContext("2d", { willReadFrequently: true })!;
  g.drawImage(img, 0, 0);
  const d = g.getImageData(0, 0, img.width, img.height).data;
  const n = img.width * img.height;
  const f: Frame = { h: new Float32Array(n), flag: new Uint8Array(n), bt: new Float32Array(n) };
  for (let i = 0; i < n; i++) {
    f.h[i] = (d[4 * i] / 255) * 20;
    f.flag[i] = d[4 * i + 1];
    f.bt[i] = 180 + (d[4 * i + 2] / 255) * 140;
  }
  return f;
}

const lonText = (x: number) => (x <= 180 ? `${x.toFixed(1)}°E` : `${(360 - x).toFixed(1)}°W`);
const latText = (x: number) => `${Math.abs(x).toFixed(1)}°${x >= 0 ? "N" : "S"}`;

export default function CloudScene() {
  const host = useRef<HTMLDivElement>(null);
  const [meta, setMeta] = useState<Meta | null>(null);
  const [frames, setFrames] = useState<Frame[]>([]);
  const [error, setError] = useState("");
  const [time, setTime] = useState(0);
  const [playing, setPlaying] = useState(true);
  const [mode, setMode] = useState<"satellite" | "height" | "source">("height");
  const [exag, setExag] = useState(15);
  const [measuredOnly, setMeasuredOnly] = useState(false);
  const [arrows, setArrows] = useState(true);
  const [pick, setPick] = useState<Pick>({ row: 90, col: 100 });
  const live = useRef({ time, playing, mode, exag, measuredOnly, arrows, dirty: true });

  useEffect(() => {
    Object.assign(live.current, { playing, mode, exag, measuredOnly, arrows, dirty: true });
  }, [playing, mode, exag, measuredOnly, arrows]);

  useEffect(() => {
    (async () => {
      const m: Meta = await (await fetch("/data/clouds.json")).json();
      setFrames(await Promise.all(m.frames.map((f) => loadFrame(`/data/${f.file}`))));
      setMeta(m);
    })().catch(() => setError("云场数据载入失败"));
  }, []);

  useEffect(() => {
    if (!meta || !host.current) return;
    const [cols, rows] = meta.size;
    const W = meta.box.lon[1] - meta.box.lon[0], D = meta.box.lat[1] - meta.box.lat[0];
    const geo = new THREE.PlaneGeometry(W, D, cols - 1, rows - 1);
    geo.rotateX(-Math.PI / 2); // row 0 (north) ends up at -z
    const pos = geo.attributes.position as THREE.BufferAttribute;
    const color = new THREE.BufferAttribute(new Float32Array(pos.count * 3), 3);
    geo.setAttribute("color", color);
    const mesh = new THREE.Mesh(geo, new THREE.MeshLambertMaterial({ vertexColors: true, side: THREE.DoubleSide }));
    const lines = new THREE.LineSegments(new THREE.BufferGeometry(), new THREE.LineBasicMaterial({ color: "#ffffff" }));
    const marker = new THREE.Mesh(new THREE.SphereGeometry(0.22, 16, 12), new THREE.MeshBasicMaterial({ color: "#ff4fd8" }));
    let shownFrame = -1;
    let acc = 0;
    const stage = createStage(host.current, [0, 17, 30], (dt) => {
      const s = live.current;
      if (s.playing) {
        s.time = (s.time + dt * 1.2) % frames.length;
        s.dirty = true;
        acc += dt;
        if (acc > 0.15) {
          acc = 0;
          setTime(s.time);
        }
      }
      if (!s.dirty) return;
      s.dirty = false;
      const i = Math.floor(s.time), j = Math.min(frames.length - 1, i + 1), w = s.time - i;
      const a = frames[i], b = frames[j];
      const unit = s.exag / 111; // km -> scene units (1 unit = 1 degree)
      for (let k = 0; k < pos.count; k++) {
        const measured = a.flag[k] === 255;
        const ha = s.measuredOnly && !measured ? 0 : a.h[k];
        const hb = s.measuredOnly && b.flag[k] !== 255 ? 0 : b.h[k];
        const h = ha * (1 - w) + hb * w;
        const bt = a.bt[k] * (1 - w) + b.bt[k] * w;
        pos.setY(k, h * unit);
        const grey = Math.min(1, Math.max(0.04, (300 - bt) / 100));
        let c: [number, number, number];
        if (a.flag[k] === 0 || (s.measuredOnly && !measured)) c = [0.03, 0.09 + grey * 0.25, 0.18 + grey * 0.3];
        else if (s.mode === "height") c = ramp(h / 17);
        else if (s.mode === "satellite") c = [grey, grey, grey * 1.04];
        else c = measured ? [0.1, 0.8, 0.65] : [0.95, 0.6, 0.15];
        color.setXYZ(k, c[0], c[1], c[2]);
      }
      pos.needsUpdate = true;
      color.needsUpdate = true;
      geo.computeVertexNormals();
      const n = Math.round(s.time) % frames.length;
      lines.visible = s.arrows;
      if (n !== shownFrame || lines.position.y !== 17 * unit) {
        shownFrame = n;
        const fl = meta.frames[n].flow;
        const pts: number[] = [];
        for (let r = 1; r < fl.rows; r += 2)
          for (let c = 1; c < fl.cols; c += 2) {
            const q = r * fl.cols + c;
            const x = -W / 2 + ((12 + 25 * c) * 0.04), z = -D / 2 + ((12 + 25 * r) * 0.04);
            const dx = fl.u[q] / 60, dz = -fl.v[q] / 60;
            const L = Math.hypot(dx, dz);
            if (L < 0.12) continue;
            const ex = x + dx, ez = z + dz, ux = (dx / L) * 0.25, uz = (dz / L) * 0.25;
            pts.push(x, 0, z, ex, 0, ez, ex, 0, ez, ex - ux - uz * 0.6, 0, ez - uz + ux * 0.6);
            pts.push(ex, 0, ez, ex - ux + uz * 0.6, 0, ez - uz - ux * 0.6);
          }
        lines.geometry.setAttribute("position", new THREE.Float32BufferAttribute(pts, 3));
        lines.geometry.computeBoundingSphere();
        lines.position.y = 17 * unit;
      }
    });
    stage.scene.add(mesh, lines, marker, new THREE.AmbientLight("#ffffff", 1.1));
    const sun = new THREE.DirectionalLight("#ffffff", 1.8);
    sun.position.set(-12, 14, 6);
    stage.scene.add(sun);
    marker.visible = false;
    const ray = new THREE.Raycaster();
    let down = [0, 0];
    const onDown = (e: PointerEvent) => (down = [e.clientX, e.clientY]);
    const onUp = (e: PointerEvent) => {
      if (Math.hypot(e.clientX - down[0], e.clientY - down[1]) > 4) return;
      const r = stage.renderer.domElement.getBoundingClientRect();
      ray.setFromCamera(new THREE.Vector2(((e.clientX - r.left) / r.width) * 2 - 1, 1 - ((e.clientY - r.top) / r.height) * 2), stage.camera);
      geo.computeBoundingSphere();
      const hit = ray.intersectObject(mesh)[0];
      if (!hit) return;
      marker.position.copy(hit.point);
      marker.visible = true;
      setPick({
        col: Math.round(((hit.point.x + W / 2) / W) * (cols - 1)),
        row: Math.round(((hit.point.z + D / 2) / D) * (rows - 1)),
      });
    };
    stage.renderer.domElement.addEventListener("pointerdown", onDown);
    stage.renderer.domElement.addEventListener("pointerup", onUp);
    live.current.dirty = true;
    return () => stage.dispose();
  }, [meta, frames]);

  const n = Math.min(frames.length - 1, Math.round(time));
  const frame = frames[n];
  let info = null;
  let section = null;
  if (meta && frame) {
    const [cols, rows] = meta.size;
    const k = pick.row * cols + pick.col;
    const lat = meta.box.lat[1] - (pick.row / (rows - 1)) * (meta.box.lat[1] - meta.box.lat[0]);
    const lon = meta.box.lon[0] + (pick.col / (cols - 1)) * (meta.box.lon[1] - meta.box.lon[0]);
    const src = frame.flag[k] === 255 ? "双星立体实测" : frame.flag[k] === 128 ? "亮温估计（立体匹配未通过）" : "官方云掩膜：晴空";
    info = (
      <p className="text-sm text-slate-300">
        {latText(lat)} {lonText(lon)} · 云顶 <b className="text-white">{frame.flag[k] ? `${frame.h[k].toFixed(1)} km` : "—"}</b> · 亮温 {frame.bt[k].toFixed(0)} K · {src}
      </p>
    );
    const dot = (measured: boolean) =>
      Array.from({ length: cols }, (_, c) => {
        const q = pick.row * cols + c;
        if (frame.flag[q] !== (measured ? 255 : 128)) return "";
        return `M${(c / (cols - 1)) * 600} ${110 - (frame.h[q] / 19) * 105}h.01`;
      }).join("");
    section = (
      <div>
        <p className="mb-1 text-xs text-slate-400">沿 {latText(lat)} 的垂直剖面（0–19 km）：青色为立体实测，橙色为亮温估计</p>
        <svg viewBox="0 0 600 112" className="w-full max-w-4xl rounded-lg bg-slate-950">
          {[5, 10, 15].map((z) => (
            <g key={z}>
              <line x1="0" x2="600" y1={110 - (z / 19) * 105} y2={110 - (z / 19) * 105} stroke="#1e293b" />
              <text x="3" y={108 - (z / 19) * 105} fill="#64748b" fontSize="8">{z} km</text>
            </g>
          ))}
          <path d={dot(false)} stroke="#f59e0b" strokeWidth="3" strokeLinecap="round" />
          <path d={dot(true)} stroke="#2dd4bf" strokeWidth="3" strokeLinecap="round" />
          <line x1={(pick.col / (cols - 1)) * 600} x2={(pick.col / (cols - 1)) * 600} y1="0" y2="112" stroke="#ff4fd8" />
        </svg>
      </div>
    );
  }

  return (
    <div className="space-y-3">
      <div className="flex flex-wrap items-center gap-3 text-sm">
        <button className="btn" onClick={() => setPlaying(!playing)}>{playing ? "⏸ 暂停" : "▶ 播放"}</button>
        <input aria-label="时间" type="range" min={0} max={Math.max(0, frames.length - 1)} step={0.05} value={time} className="w-48"
          onChange={(e) => { const v = +e.target.value; live.current.time = v; live.current.dirty = true; setTime(v); setPlaying(false); }} />
        <span className="font-mono text-cyan-300">{meta?.frames[n]?.time.replace("T", " ") ?? "…"}</span>
        <select className="field" value={mode} onChange={(e) => setMode(e.target.value as typeof mode)}>
          <option value="height">按云顶高度着色</option>
          <option value="satellite">按红外亮温着色（卫星观感）</option>
          <option value="source">按数据来源着色（实测/估计）</option>
        </select>
        <label className="flex items-center gap-2">垂直夸张 ×{exag}<input type="range" min={1} max={30} value={exag} onChange={(e) => setExag(+e.target.value)} /></label>
        <label className="flex items-center gap-1"><input type="checkbox" checked={measuredOnly} onChange={(e) => setMeasuredOnly(e.target.checked)} />只看立体实测</label>
        <label className="flex items-center gap-1"><input type="checkbox" checked={arrows} onChange={(e) => setArrows(e.target.checked)} />云运动矢量</label>
      </div>
      <div className="relative">
        <div ref={host} className="h-[62vh] min-h-[420px] overflow-hidden rounded-xl border border-slate-800" />
        {!frames.length && <p className="absolute inset-0 grid place-items-center text-slate-400">{error || "正在载入 7 帧立体云场…"}</p>}
        <div className="pointer-events-none absolute left-3 top-3 rounded-lg bg-black/60 px-3 py-2 text-xs text-slate-300">
          Himawari-9 × GOES-18 双星立体 · 25°S–5°N, 170°E–170°W · 上方为北 · 拖动旋转 / 滚轮缩放 / 单击取值
          {meta && <div>本帧立体实测覆盖 {(meta.frames[n].measuredFraction * 100).toFixed(0)}% 格点</div>}
        </div>
      </div>
      {info}
      {section}
    </div>
  );
}
