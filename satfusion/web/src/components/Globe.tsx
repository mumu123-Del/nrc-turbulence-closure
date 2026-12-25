"use client";

import { useEffect, useRef, useState } from "react";
import * as THREE from "three";
import { degreesLat, degreesLong, eciToEcf, eciToGeodetic, gstime, propagate, twoline2satrec, type SatRec } from "satellite.js";
import { createStage } from "@/lib/three";

const WANTED: { match: string; group: string; color: string; swathKm?: number }[] = [
  { match: "SENTINEL-1A", group: "Sentinel", color: "#38bdf8", swathKm: 250 },
  { match: "SENTINEL-1C", group: "Sentinel", color: "#38bdf8", swathKm: 250 },
  { match: "SENTINEL-2A", group: "Sentinel", color: "#22d3ee", swathKm: 290 },
  { match: "SENTINEL-2B", group: "Sentinel", color: "#22d3ee", swathKm: 290 },
  { match: "SENTINEL-2C", group: "Sentinel", color: "#22d3ee", swathKm: 290 },
  { match: "SENTINEL-3A", group: "Sentinel", color: "#818cf8", swathKm: 1270 },
  { match: "SENTINEL-3B", group: "Sentinel", color: "#818cf8", swathKm: 1270 },
  { match: "SENTINEL-5P", group: "Sentinel", color: "#c084fc", swathKm: 2600 },
  { match: "LANDSAT 8", group: "Landsat", color: "#4ade80", swathKm: 185 },
  { match: "LANDSAT 9", group: "Landsat", color: "#4ade80", swathKm: 185 },
  { match: "NOAA 20", group: "极轨气象", color: "#facc15", swathKm: 3000 },
  { match: "NOAA 21", group: "极轨气象", color: "#facc15", swathKm: 3000 },
  { match: "FENGYUN 3D", group: "极轨气象", color: "#fb923c", swathKm: 2900 },
  { match: "FENGYUN 3E", group: "极轨气象", color: "#fb923c", swathKm: 2900 },
  { match: "FENGYUN 3F", group: "极轨气象", color: "#fb923c", swathKm: 2900 },
  { match: "HIMAWARI-9", group: "静止", color: "#f472b6" },
  { match: "GOES 18", group: "静止", color: "#f472b6" },
  { match: "GOES 19", group: "静止", color: "#f472b6" },
  { match: "FENGYUN 4B", group: "静止", color: "#ef4444" },
];
const R = 6371;
type Sat = (typeof WANTED)[number] & { rec: SatRec };

const toScene = (p: { x: number; y: number; z: number }) => new THREE.Vector3(p.x / R, p.z / R, -p.y / R);
function positionAt(rec: SatRec, date: Date) {
  const pv = propagate(rec, date);
  if (!pv || typeof pv.position !== "object") return null;
  const gmst = gstime(date);
  return { v: toScene(eciToEcf(pv.position, gmst)), geo: eciToGeodetic(pv.position, gmst) };
}

export default function Globe() {
  const host = useRef<HTMLDivElement>(null);
  const [sats, setSats] = useState<Sat[]>([]);
  const [source, setSource] = useState("");
  const [speed, setSpeed] = useState(120);
  const [hidden, setHidden] = useState<string[]>([]);
  const [selected, setSelected] = useState("SENTINEL-2A");
  const [clock, setClock] = useState("");
  const [readout, setReadout] = useState("");
  const [daily, setDaily] = useState(false);
  const live = useRef({ speed, hidden, selected, daily, time: 0 });

  useEffect(() => {
    Object.assign(live.current, { speed, hidden, selected, daily });
  }, [speed, hidden, selected, daily]);

  useEffect(() => {
    fetch("/api/tle")
      .then((r) => r.json())
      .then((j: { tle: string; source: string; fetchedAt: string | null }) => {
        const lines = j.tle.split("\n").map((l) => l.trimEnd());
        const found: Sat[] = [];
        for (const w of WANTED) {
          const i = lines.findIndex((l) => l === w.match || l.startsWith(`${w.match} (`));
          if (i >= 0) found.push({ ...w, rec: twoline2satrec(lines[i + 1], lines[i + 2]) });
        }
        setSats(found);
        setSource(j.source + (j.fetchedAt ? ` ${j.fetchedAt.slice(0, 16).replace("T", " ")}Z` : ""));
      })
      .catch(() => setSource("轨道根数载入失败"));
  }, []);

  useEffect(() => {
    if (!host.current || !sats.length) return;
    live.current.time ||= Date.now();
    const loader = new THREE.TextureLoader();
    loader.crossOrigin = "anonymous";
    const load = (u: string) => {
      const t = loader.load(u);
      t.colorSpace = THREE.SRGBColorSpace;
      return t;
    };
    const base = load("/data/earth.jpg");
    const yesterday = new Date(Date.now() - 86400_000).toISOString().slice(0, 10);
    let today: THREE.Texture | null = null;
    const earthMat = new THREE.MeshBasicMaterial({ map: base });
    const earth = new THREE.Mesh(new THREE.SphereGeometry(1, 96, 64), earthMat);

    const objects = sats.map((s) => {
      const color = new THREE.Color(s.color);
      const dot = new THREE.Mesh(new THREE.SphereGeometry(s.swathKm ? 0.018 : 0.07, 12, 8), new THREE.MeshBasicMaterial({ color }));
      const track = new THREE.Line(new THREE.BufferGeometry(), new THREE.LineBasicMaterial({ color, transparent: true, opacity: 0.45 }));
      const swathGeo = new THREE.BufferGeometry();
      const swath = new THREE.Mesh(swathGeo, new THREE.MeshBasicMaterial({ color, transparent: true, opacity: 0.22, side: THREE.DoubleSide, depthWrite: false }));
      return { s, dot, track, swath, at: 0 };
    });

    let tick = 0;
    const stage = createStage(host.current, [-1.6, 1.3, -2.4], (dt) => {
      const st = live.current;
      st.time += dt * 1000 * st.speed;
      const now = new Date(st.time);
      if (st.daily && !today)
        today = load(
          `https://gibs.earthdata.nasa.gov/wms/epsg4326/best/wms.cgi?SERVICE=WMS&REQUEST=GetMap&VERSION=1.3.0&LAYERS=BlueMarble_ShadedRelief_Bathymetry,VIIRS_NOAA20_CorrectedReflectance_TrueColor&CRS=EPSG:4326&BBOX=-90,-180,90,180&WIDTH=2048&HEIGHT=1024&FORMAT=image/jpeg&TIME=${yesterday}`,
        );
      const map = st.daily && today ? today : base;
      if (earthMat.map !== map) { earthMat.map = map; earthMat.needsUpdate = true; }
      for (const o of objects) {
        const vis = !st.hidden.includes(o.s.group);
        o.dot.visible = o.track.visible = o.swath.visible = vis;
        const p = positionAt(o.s.rec, now);
        if (!p) continue;
        o.dot.position.copy(p.v);
        // rebuild tracks when the simulated clock has moved by a minute
        if (vis && Math.abs(st.time - o.at) > 60_000) {
          o.at = st.time;
          const pts: THREE.Vector3[] = [];
          const ground: THREE.Vector3[] = [];
          for (let m = -50; m <= 50; m += 1) {
            const q = positionAt(o.s.rec, new Date(st.time + m * 60_000));
            if (!q) continue;
            pts.push(q.v);
            if (m <= 0) ground.push(q.v.clone().normalize().multiplyScalar(1.004));
          }
          o.track.geometry.setFromPoints(pts);
          if (o.s.swathKm) {
            const tri: THREE.Vector3[] = [];
            const half = o.s.swathKm / 2 / R;
            for (let i = 1; i < ground.length; i++) {
              const side = (k: number) => {
                const a = ground[k], b = ground[k === 0 ? 1 : k - 1];
                const n = new THREE.Vector3().crossVectors(a, b).normalize().multiplyScalar(k === 0 ? -half : half);
                return [a.clone().add(n).setLength(1.004), a.clone().sub(n).setLength(1.004)];
              };
              const [l0, r0] = side(i - 1), [l1, r1] = side(i);
              tri.push(l0, r0, l1, l1, r0, r1);
            }
            o.swath.geometry.setFromPoints(tri);
          }
        }
      }
      tick += dt;
      if (tick > 0.3) {
        tick = 0;
        setClock(now.toISOString().slice(0, 19).replace("T", " ") + " UTC");
        const o = objects.find((x) => x.s.match === st.selected) ?? objects[0];
        const p = o && positionAt(o.s.rec, now);
        if (p)
          setReadout(`${o.s.match}：纬度 ${degreesLat(p.geo.latitude).toFixed(2)}°，经度 ${degreesLong(p.geo.longitude).toFixed(2)}°，高度 ${p.geo.height.toFixed(0)} km`);
      }
    });
    stage.scene.add(earth);
    objects.forEach((o) => stage.scene.add(o.dot, o.track, o.swath));
    return () => { base.dispose(); today?.dispose(); stage.dispose(); };
  }, [sats]);

  const groups = [...new Set(WANTED.map((w) => w.group))];
  return (
    <div className="space-y-3">
      <div className="flex flex-wrap items-center gap-3 text-sm">
        <span className="font-mono text-cyan-300">{clock || "…"}</span>
        {[1, 30, 120, 600].map((v) => (
          <button key={v} className={`btn ${speed === v ? "btn-on" : ""}`} onClick={() => setSpeed(v)}>{v}×</button>
        ))}
        <button className="btn" onClick={() => { live.current.time = Date.now(); setSpeed(1); }}>回到现在</button>
        {groups.map((g) => (
          <label key={g} className="flex items-center gap-1">
            <input type="checkbox" checked={!hidden.includes(g)} onChange={() => setHidden(hidden.includes(g) ? hidden.filter((x) => x !== g) : [...hidden, g])} />{g}
          </label>
        ))}
        <label className="flex items-center gap-1"><input type="checkbox" checked={daily} onChange={(e) => setDaily(e.target.checked)} />叠加昨日 VIIRS 真彩底图</label>
        <select className="field" value={selected} onChange={(e) => setSelected(e.target.value)}>
          {sats.map((s) => <option key={s.match}>{s.match}</option>)}
        </select>
      </div>
      <div ref={host} className="h-[64vh] min-h-[420px] overflow-hidden rounded-xl border border-slate-800" />
      <p className="text-sm text-slate-300">{readout}</p>
      <p className="text-xs text-slate-500">SGP4 轨道外推 · 根数来源：{source || "载入中"} · 色带为星下扫幅的近似宽度，不代表实际开机成像计划。</p>
    </div>
  );
}
