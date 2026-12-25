"use client";

import { useEffect, useRef, useState } from "react";
import * as THREE from "three";
import { createStage, ramp } from "@/lib/three";

type Meta = {
  box: { lat: [number, number]; lon: [number, number] };
  size: [number, number];
  frames: { time: string; a: string; b: string }[];
};
type Frame = Record<"model" | "prob" | "bt" | "unc" | "lut" | "polar", Float32Array>;
type Geometry3d = "model" | "polar" | "lut";

async function pixels(src: string) {
  const img = new Image();
  img.src = src;
  await img.decode();
  const c = document.createElement("canvas");
  c.width = img.width;
  c.height = img.height;
  const g = c.getContext("2d", { willReadFrequently: true })!;
  g.drawImage(img, 0, 0);
  return g.getImageData(0, 0, img.width, img.height).data;
}

async function loadFrame(a: string, b: string): Promise<Frame> {
  const [da, db] = await Promise.all([pixels(`/data/learn/${a}`), pixels(`/data/learn/${b}`)]);
  const n = da.length / 4;
  const make = () => new Float32Array(n);
  const f: Frame = { model: make(), prob: make(), bt: make(), unc: make(), lut: make(), polar: make() };
  for (let i = 0; i < n; i++) {
    f.model[i] = (da[4 * i] / 255) * 20;
    f.prob[i] = da[4 * i + 1] / 255;
    f.bt[i] = 180 + (da[4 * i + 2] / 255) * 140;
    f.unc[i] = (db[4 * i] / 255) * 10;
    f.lut[i] = (db[4 * i + 1] / 255) * 20;
    f.polar[i] = (db[4 * i + 2] / 255) * 20;
  }
  return f;
}

export default function LearnedScene() {
  const host = useRef<HTMLDivElement>(null);
  const [meta, setMeta] = useState<Meta | null>(null);
  const [frames, setFrames] = useState<Frame[]>([]);
  const [error, setError] = useState("");
  const [index, setIndex] = useState(0);
  const [playing, setPlaying] = useState(true);
  const [geometry, setGeometry] = useState<Geometry3d>("model");
  const [color, setColor] = useState<"height" | "satellite" | "uncertainty">("height");
  const [exag, setExag] = useState(20);
  const [pick, setPick] = useState({ row: 90, col: 133 });
  const live = useRef({ index, geometry, color, exag, dirty: true });

  useEffect(() => {
    Object.assign(live.current, { index, geometry, color, exag, dirty: true });
  }, [index, geometry, color, exag]);

  useEffect(() => {
    (async () => {
      const m: Meta = await (await fetch("/data/learn/eastasia.json")).json();
      setFrames(await Promise.all(m.frames.map((f) => loadFrame(f.a, f.b))));
      setMeta(m);
    })().catch(() => setError("模型云场数据载入失败"));
  }, []);

  useEffect(() => {
    if (!playing || frames.length === 0) return;
    const id = setInterval(() => setIndex((i) => (i + 1) % frames.length), 900);
    return () => clearInterval(id);
  }, [playing, frames.length]);

  useEffect(() => {
    if (!meta || !host.current) return;
    const [cols, rows] = meta.size;
    const k = 0.75; // scene units per degree
    const W = (meta.box.lon[1] - meta.box.lon[0]) * k, D = (meta.box.lat[1] - meta.box.lat[0]) * k;
    const geo = new THREE.PlaneGeometry(W, D, cols - 1, rows - 1);
    geo.rotateX(-Math.PI / 2);
    const pos = geo.attributes.position as THREE.BufferAttribute;
    const col = new THREE.BufferAttribute(new Float32Array(pos.count * 3), 3);
    geo.setAttribute("color", col);
    const mesh = new THREE.Mesh(geo, new THREE.MeshLambertMaterial({ vertexColors: true, side: THREE.DoubleSide }));
    const marker = new THREE.Mesh(new THREE.SphereGeometry(0.22, 16, 12), new THREE.MeshBasicMaterial({ color: "#ff4fd8" }));
    marker.visible = false;
    const stage = createStage(host.current, [0, 18, 29], () => {
      const s = live.current;
      if (!s.dirty) return;
      s.dirty = false;
      const f = frames[s.index];
      const unit = (s.exag / 111) * k;
      for (let i = 0; i < pos.count; i++) {
        const cloudy = f.prob[i] > 0.5;
        const h = cloudy ? f[s.geometry][i] : 0;
        pos.setY(i, h * unit);
        const grey = Math.min(1, Math.max(0.04, (300 - f.bt[i]) / 100));
        let c: [number, number, number];
        if (!cloudy) c = [0.03, 0.09 + grey * 0.25, 0.18 + grey * 0.3];
        else if (s.color === "height") c = ramp(h / 16);
        else if (s.color === "uncertainty") c = ramp(f.unc[i] / 7);
        else c = [grey, grey, grey * 1.04];
        col.setXYZ(i, c[0], c[1], c[2]);
      }
      pos.needsUpdate = true;
      col.needsUpdate = true;
      geo.computeVertexNormals();
      geo.computeBoundingSphere();
    });
    stage.scene.add(mesh, marker, new THREE.AmbientLight("#ffffff", 1.1));
    const sun = new THREE.DirectionalLight("#ffffff", 1.8);
    sun.position.set(-12, 14, 6);
    stage.scene.add(sun);
    const ray = new THREE.Raycaster();
    let down = [0, 0];
    const el = stage.renderer.domElement;
    el.addEventListener("pointerdown", (e) => (down = [e.clientX, e.clientY]));
    el.addEventListener("pointerup", (e) => {
      if (Math.hypot(e.clientX - down[0], e.clientY - down[1]) > 4) return;
      const r = el.getBoundingClientRect();
      ray.setFromCamera(new THREE.Vector2(((e.clientX - r.left) / r.width) * 2 - 1, 1 - ((e.clientY - r.top) / r.height) * 2), stage.camera);
      const hit = ray.intersectObject(mesh)[0];
      if (!hit) return;
      marker.position.copy(hit.point);
      marker.visible = true;
      setPick({
        col: Math.round(((hit.point.x + W / 2) / W) * (cols - 1)),
        row: Math.round(((hit.point.z + D / 2) / D) * (rows - 1)),
      });
    });
    live.current.dirty = true;
    return () => stage.dispose();
  }, [meta, frames]);

  const f = frames[index];
  let detail = null;
  if (meta && f) {
    const [cols, rows] = meta.size;
    const q = pick.row * cols + pick.col;
    const lat = meta.box.lat[1] - (pick.row / (rows - 1)) * (meta.box.lat[1] - meta.box.lat[0]);
    const lon = meta.box.lon[0] + (pick.col / (cols - 1)) * (meta.box.lon[1] - meta.box.lon[0]);
    const y = (h: number) => 118 - (Math.min(h, 18) / 18) * 110;
    const path = (v: Float32Array) =>
      Array.from({ length: cols }, (_, c) => {
        const i = pick.row * cols + c;
        return f.prob[i] > 0.5 ? `M${(c / (cols - 1)) * 600} ${y(v[i])}h.01` : "";
      }).join("");
    detail = (
      <div className="space-y-2">
        <p className="text-sm text-slate-300">
          {lat.toFixed(1)}°N {lon.toFixed(1)}°E ·{" "}
          {f.prob[q] > 0.5 ? (
            <>
              模型云顶 <b className="text-white">{f.model[q].toFixed(1)} km</b>（80% 区间宽 {f.unc[q].toFixed(1)} km）· 极轨订正后 {f.polar[q].toFixed(1)} km · 查找表 {f.lut[q].toFixed(1)} km
            </>
          ) : (
            "模型判为晴空"
          )}{" "}
          · 亮温 {f.bt[q].toFixed(0)} K
        </p>
        <svg viewBox="0 0 600 122" className="w-full max-w-4xl rounded-lg bg-slate-950" role="img" aria-label="沿所选纬度的垂直剖面">
          {[5, 10, 15].map((z) => (
            <g key={z}>
              <line x1="0" x2="600" y1={y(z)} y2={y(z)} stroke="#1e293b" />
              <text x="3" y={y(z) - 2} fill="#64748b" fontSize="8">{z} km</text>
            </g>
          ))}
          <path d={path(f.lut)} stroke="#f59e0b" strokeWidth="2" strokeLinecap="round" />
          <path d={path(f.model)} stroke="#2dd4bf" strokeWidth="3" strokeLinecap="round" />
          <line x1={(pick.col / (cols - 1)) * 600} x2={(pick.col / (cols - 1)) * 600} y1="0" y2="122" stroke="#ff4fd8" />
        </svg>
        <p className="text-xs text-slate-500">剖面：青色为网络中位数，橙色为单波段查找表。点击三维面任意处换位置。</p>
      </div>
    );
  }

  return (
    <div className="space-y-3">
      <p className="text-sm text-slate-400">
        网络只看 Himawari-9 一颗星的 6 个热红外波段，云高的标签来自太平洋上 H9×GOES-18 的立体视差。东亚没有双星立体，这里是模型的推广结果，用极轨 VIIRS 检验（见“模型检验”页）。
      </p>
      <div className="flex flex-wrap items-center gap-3 text-sm">
        <button className="btn" onClick={() => setPlaying(!playing)}>{playing ? "⏸ 暂停" : "▶ 播放"}</button>
        <input aria-label="时间帧" type="range" min={0} max={Math.max(0, frames.length - 1)} value={index} className="w-40"
          onChange={(e) => { setIndex(+e.target.value); setPlaying(false); }} />
        <span className="font-mono text-cyan-300">{meta?.frames[index]?.time.replace("T", " ") ?? "…"}</span>
        <select aria-label="几何来源" className="field" value={geometry} onChange={(e) => setGeometry(e.target.value as Geometry3d)}>
          <option value="model">几何：多波段网络</option>
          <option value="polar">几何：网络＋极轨订正</option>
          <option value="lut">几何：单波段查找表（基线）</option>
        </select>
        <select aria-label="着色" className="field" value={color} onChange={(e) => setColor(e.target.value as typeof color)}>
          <option value="height">按高度着色</option>
          <option value="uncertainty">按不确定性着色</option>
          <option value="satellite">按红外亮温着色</option>
        </select>
        <label className="flex items-center gap-2">
          垂直夸张 {exag}×
          <input type="range" min={5} max={45} value={exag} onChange={(e) => setExag(+e.target.value)} />
        </label>
      </div>
      {error && <p className="text-amber-400">{error}</p>}
      <div ref={host} className="h-[520px] w-full overflow-hidden rounded-xl border border-slate-800 bg-slate-950" />
      {detail}
    </div>
  );
}
