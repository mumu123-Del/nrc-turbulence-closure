"use client";

import { useEffect, useRef, useState } from "react";
import * as THREE from "three";
import { createStage, ramp } from "@/lib/three";

type Raw = {
  box: { lat: [number, number]; lon: [number, number] };
  rows: number; cols: number; times: string[]; cycle: string;
  levels: { model: number; hPa: number; km: number }[];
  massMax: number; mass: string; aodMax: number; aod: string; windHPa: number[]; wind: string;
};
type Data = Omit<Raw, "mass" | "aod" | "wind"> & { mass: Uint8Array; aod: Uint8Array; wind: Int8Array };

const bytes = (s: string) => Uint8Array.from(atob(s), (c) => c.charCodeAt(0));
const N = 14000;

export default function AerosolScene() {
  const host = useRef<HTMLDivElement>(null);
  const [region, setRegion] = useState("eastasia");
  const [data, setData] = useState<Data | null>(null);
  const [hour, setHour] = useState(0);
  const [playing, setPlaying] = useState(true);
  const [exag, setExag] = useState(60);
  const [showAod, setShowAod] = useState(true);
  const [error, setError] = useState("");
  const live = useRef({ hour: 0, playing: true, exag: 60, showAod: true });

  useEffect(() => {
    Object.assign(live.current, { playing, exag, showAod });
  }, [playing, exag, showAod]);

  useEffect(() => {
    let off = false;
    fetch(`/data/aerosol_${region}.json`)
      .then((r) => r.json())
      .then((r: Raw) => {
        if (!off) setData({ ...r, mass: bytes(r.mass), aod: bytes(r.aod), wind: new Int8Array(bytes(r.wind).buffer) });
      })
      .catch(() => setError("气溶胶数据载入失败"));
    return () => { off = true; };
  }, [region]);

  useEffect(() => {
    if (!data || !host.current) return;
    const { rows, cols, levels, windHPa } = data;
    const [lat0, lat1] = data.box.lat, [lon0, lon1] = data.box.lon;
    const W = lon1 - lon0, D = lat1 - lat0, cells = rows * cols, nT = data.times.length;

    // cumulative distribution over (level, cell) per time step, weighted by concentration x layer depth
    const depth = levels.map((l, i) => (i + 1 < levels.length ? levels[i + 1].km - l.km : 2.5));
    const cdf = Array.from({ length: nT }, (_, t) => {
      const c = new Float32Array(levels.length * cells);
      let s = 0;
      for (let l = 0; l < levels.length; l++)
        for (let q = 0; q < cells; q++) {
          const m = (data.mass[(t * levels.length + l) * cells + q] / 255) ** 2;
          s += m * depth[l];
          c[l * cells + q] = s;
        }
      return c;
    });

    const part = Array.from({ length: N }, () => ({ lat: 0, lon: 0, l: 0, age: 0, life: 0, rel: 0 }));
    const spawn = (p: (typeof part)[number], t: number) => {
      const c = cdf[t], x = Math.random() * c[c.length - 1];
      let lo = 0, hi = c.length - 1;
      while (lo < hi) {
        const mid = (lo + hi) >> 1;
        if (c[mid] < x) lo = mid + 1;
        else hi = mid;
      }
      p.l = Math.floor(lo / cells);
      const q = lo % cells;
      p.lat = lat0 + Math.floor(q / cols) + Math.random() - 0.5;
      p.lon = lon0 + (q % cols) + Math.random() - 0.5;
      p.rel = data.mass[t * levels.length * cells + lo] / 255;
      p.age = 0;
      p.life = 4 + Math.random() * 8; // hours
    };
    part.forEach((p) => { spawn(p, 0); p.age = Math.random() * p.life; });

    const windAt = (t: number, w: number, hPa: number, q: number, comp: number) => {
      let k = 0;
      while (k < windHPa.length - 2 && hPa < windHPa[k + 1]) k++;
      const f = Math.min(1, Math.max(0, (Math.log(windHPa[k]) - Math.log(hPa)) / (Math.log(windHPa[k]) - Math.log(windHPa[k + 1]))));
      const at = (tt: number, kk: number) => data.wind[((tt * windHPa.length + kk) * 2 + comp) * cells + q];
      const u0 = at(t, k) * (1 - f) + at(t, k + 1) * f;
      const t2 = Math.min(nT - 1, t + 1);
      return u0 * (1 - w) + (at(t2, k) * (1 - f) + at(t2, k + 1) * f) * w;
    };

    const geo = new THREE.BufferGeometry();
    const pos = new THREE.BufferAttribute(new Float32Array(N * 3), 3);
    const col = new THREE.BufferAttribute(new Float32Array(N * 3), 3);
    geo.setAttribute("position", pos);
    geo.setAttribute("color", col);
    const points = new THREE.Points(geo, new THREE.PointsMaterial({ size: 0.22, vertexColors: true, transparent: true, opacity: 0.85, depthWrite: false }));
    points.frustumCulled = false;

    const tex = new THREE.TextureLoader().load("/data/earth.jpg");
    tex.colorSpace = THREE.SRGBColorSpace;
    tex.repeat.set(W / 360, D / 180);
    tex.offset.set((lon0 + 180) / 360, (lat0 + 90) / 180);
    const plane = () => new THREE.PlaneGeometry(W, D).rotateX(-Math.PI / 2);
    const ground = new THREE.Mesh(plane(), new THREE.MeshBasicMaterial({ map: tex }));

    const canvas = document.createElement("canvas");
    canvas.width = cols;
    canvas.height = rows;
    const g = canvas.getContext("2d")!;
    const aodTex = new THREE.CanvasTexture(canvas);
    const aodPlane = new THREE.Mesh(plane(), new THREE.MeshBasicMaterial({ map: aodTex, transparent: true, depthWrite: false }));
    aodPlane.position.y = 0.03;
    let drawn = -1, acc = 0;

    const stage = createStage(host.current, [0, W * 0.6, D * 1.15], (dt) => {
      const s = live.current;
      const step = s.playing ? dt * 3 : 0; // forecast hours per frame
      s.hour = (s.hour + step) % ((nT - 1) * 6);
      acc += dt;
      if (s.playing && acc > 0.2) { acc = 0; setHour(s.hour); }
      const t = Math.min(nT - 2, Math.floor(s.hour / 6)), w = s.hour / 6 - t;
      const n = Math.round(s.hour / 6);
      aodPlane.visible = s.showAod;
      if (n !== drawn) {
        drawn = n;
        const img = g.createImageData(cols, rows);
        for (let r = 0; r < rows; r++)
          for (let c = 0; c < cols; c++) {
            const v = (data.aod[n * cells + (rows - 1 - r) * cols + c] / 255) * data.aodMax;
            const rgb = ramp(v / 1.2), k = (r * cols + c) * 4;
            img.data.set([rgb[0] * 255, rgb[1] * 255, rgb[2] * 255, Math.min(190, v * 320)], k);
          }
        g.putImageData(img, 0, 0);
        aodTex.needsUpdate = true;
      }
      for (let i = 0; i < N; i++) {
        const p = part[i];
        const q = Math.round(p.lat - lat0) * cols + Math.round(p.lon - lon0);
        const lev = levels[p.l];
        const u = windAt(t, w, lev.hPa, q, 0), v = windAt(t, w, lev.hPa, q, 1);
        p.lat += (v * 3600 * step) / 111195;
        p.lon += (u * 3600 * step) / (111195 * Math.cos((p.lat * Math.PI) / 180));
        p.age += step;
        if (p.age > p.life || p.lat < lat0 || p.lat > lat1 || p.lon < lon0 || p.lon > lon1) spawn(p, n);
        pos.setXYZ(i, p.lon - lon0 - W / 2, (lev.km * s.exag) / 111 + 0.05, D / 2 - (p.lat - lat0));
        const c = ramp(p.rel);
        col.setXYZ(i, c[0], c[1], c[2]);
      }
      pos.needsUpdate = true;
      col.needsUpdate = true;
    });
    stage.scene.add(ground, aodPlane, points);
    return () => { tex.dispose(); aodTex.dispose(); stage.dispose(); };
  }, [data]);

  const n = data ? Math.round(hour / 6) : 0;
  return (
    <div className="space-y-3">
      <div className="flex flex-wrap items-center gap-3 text-sm">
        <select className="field" value={region} onChange={(e) => { live.current.hour = 0; setHour(0); setRegion(e.target.value); }}>
          <option value="eastasia">东亚 15–50°N, 95–145°E</option>
          <option value="sahara">撒哈拉–大西洋 0–35°N, 40°W–10°E</option>
        </select>
        <button className="btn" onClick={() => setPlaying(!playing)}>{playing ? "⏸ 暂停" : "▶ 播放"}</button>
        <input aria-label="预报时效" type="range" min={0} max={47.9} step={0.1} value={hour} className="w-48"
          onChange={(e) => { live.current.hour = +e.target.value; setHour(+e.target.value); setPlaying(false); }} />
        <span className="font-mono text-cyan-300">+{hour.toFixed(0)} h{data ? ` · 场：${data.times[n]?.replace("T", " ")}` : ""}</span>
        <label className="flex items-center gap-2">垂直夸张 ×{exag}<input type="range" min={10} max={120} value={exag} onChange={(e) => setExag(+e.target.value)} /></label>
        <label className="flex items-center gap-1"><input type="checkbox" checked={showAod} onChange={(e) => setShowAod(e.target.checked)} />地面投影：550nm 光学厚度</label>
      </div>
      <div className="relative">
        <div ref={host} className="h-[62vh] min-h-[420px] overflow-hidden rounded-xl border border-slate-800" />
        {!data && <p className="absolute inset-0 grid place-items-center text-slate-400">{error || "载入中…"}</p>}
        <div className="pointer-events-none absolute left-3 top-3 max-w-md rounded-lg bg-black/60 px-3 py-2 text-xs text-slate-300">
          {data?.cycle} · 细粒子(PMTF)分 {data?.levels.length} 个模式层（约 0–{data?.levels.at(-1)?.km.toFixed(0)} km）· 粒子按各层风移动，颜色=相对浓度（最大约 {data?.massMax.toFixed(0)} µg/kg）。
          这是模式预报场，不是卫星反演；层高按标准大气近似。
        </div>
      </div>
    </div>
  );
}
