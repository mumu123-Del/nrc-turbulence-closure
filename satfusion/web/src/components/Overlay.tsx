/* eslint-disable @next/next/no-img-element */
"use client";

import { useEffect, useState } from "react";

type Box = [number, number, number, number]; // west, south, east, north
type Layer = { id: string; label: string; kind: "gibs" | "band" | "pc" | "upload"; on: boolean; opacity: number; blend: string; src?: string; box?: Box; daily?: boolean };
type Item = { id: string; time: string; cloud: number | null; platform: string; coverage: number };

const g = (id: string, label: string, daily: boolean, on = false): Layer => ({ id, label, kind: "gibs", daily, on, opacity: 1, blend: "normal" });
const GIBS: Layer[] = [
  g("BlueMarble_ShadedRelief_Bathymetry", "底图", false, true),
  g("VIIRS_NOAA20_CorrectedReflectance_TrueColor", "NOAA-20 VIIRS 真彩（极轨）", true, true),
  g("MODIS_Aqua_CorrectedReflectance_TrueColor", "Aqua MODIS 真彩（极轨）", true),
  g("HLS_S30_Nadir_BRDF_Adjusted_Reflectance", "Sentinel-2 30m（HLS）", true),
  g("HLS_L30_Nadir_BRDF_Adjusted_Reflectance", "Landsat-8/9 30m（HLS）", true),
  g("OPERA_L2_Radiometric_Terrain_Corrected_SAR_Sentinel-1", "Sentinel-1 雷达", true),
  g("Himawari_AHI_Band13_Clean_Infrared", "Himawari B13 红外（最新）", false),
  g("Himawari_AHI_Band3_Red_Visible_1km", "Himawari B3 可见光（最新）", false),
  g("Himawari_AHI_Air_Mass", "Himawari 气团合成（最新）", false),
  g("GOES-West_ABI_Band13_Clean_Infrared", "GOES-West B13（最新）", false),
  g("GOES-East_ABI_Band13_Clean_Infrared", "GOES-East B13（最新）", false),
  g("GOES-East_ABI_GeoColor", "GOES-East GeoColor（最新）", false),
  g("VIIRS_NOAA20_AOD_Dark_Target_Land_Ocean", "气溶胶光学厚度 VIIRS", true),
  g("OMI_Absorbing_Aerosol_Optical_Depth", "吸收性气溶胶 OMI", true),
];
const REGIONS: Record<string, Box> = {
  "立体试验区（中太平洋）": [170, -25, 190, 5],
  东亚: [95, 15, 145, 50],
  华北平原: [112, 34, 122, 42],
  北京周边: [115.8, 39.5, 117.0, 40.3],
  西北太平洋: [115, 0, 165, 40],
  美国西部: [-125, 30, -100, 48],
  撒哈拉西部: [-25, 8, 10, 32],
};
const BANDS: Record<string, { value: string; label: string; extra: string }[]> = {
  "sentinel-2-l2a": [
    { value: "visual", label: "真彩", extra: "assets=visual" },
    ...["B02 蓝", "B03 绿", "B04 红", "B05 红边", "B08 近红外", "B11 短波红外1", "B12 短波红外2"].map((s) => {
      const [b, n] = s.split(" ");
      return { value: b, label: `${b} ${n}`, extra: `assets=${b}&rescale=1000,7000` };
    }),
  ],
  "landsat-c2-l2": [
    ...["coastal 海岸蓝", "blue 蓝", "green 绿", "red 红", "nir08 近红外", "swir16 短波红外1", "swir22 短波红外2"].map((s) => {
      const [b, n] = s.split(" ");
      return { value: b, label: `${b} ${n}`, extra: `assets=${b}&rescale=7000,22000` };
    }),
    { value: "lwir11", label: "lwir11 热红外", extra: "assets=lwir11&rescale=35000,50000&colormap_name=inferno" },
  ],
  "sentinel-1-rtc": [
    { value: "vv", label: "VV 极化", extra: "assets=vv&rescale=0,0.4" },
    { value: "vh", label: "VH 极化", extra: "assets=vh&rescale=0,0.1" },
  ],
};

export default function Overlay() {
  const [box, setBox] = useState<Box>(REGIONS["东亚"]);
  const [draft, setDraft] = useState(REGIONS["东亚"].join(", "));
  const [date, setDate] = useState(() => new Date(Date.now() - 2 * 86400_000).toISOString().slice(0, 10));
  const [layers, setLayers] = useState<Layer[]>(GIBS);
  const [bandTime, setBandTime] = useState("");
  const [collection, setCollection] = useState("sentinel-2-l2a");
  const [band, setBand] = useState("B08");
  const [items, setItems] = useState<Item[]>([]);
  const [msg, setMsg] = useState("");
  const [views, setViews] = useState<{ id: number; name: string; config: { box: Box; date: string; on: [string, number, string][] } }[]>([]);
  const [upBox, setUpBox] = useState("70, -10, 140, 60");

  const loadViews = () => fetch("/api/views").then((r) => r.json()).then((j) => Array.isArray(j) && setViews(j)).catch(() => {});
  useEffect(() => {
    loadViews();
    fetch("/data/bands.json").then((r) => r.json()).then((j: { time: string; box: { lat: number[]; lon: number[] }; items: { file: string; label: string }[] }) => {
      setBandTime(j.time);
      const b: Box = [j.box.lon[0], j.box.lat[0], j.box.lon[1], j.box.lat[1]];
      setLayers((l) => [...l.filter((x) => x.kind !== "band"), ...j.items.map((i): Layer => ({ id: i.file, label: i.label, kind: "band", on: false, opacity: 1, blend: "normal", src: `/data/${i.file}`, box: b }))]);
    }).catch(() => {});
  }, []);

  const [w, s, e, n] = box;
  const W = 900;
  const H = Math.max(200, Math.min(1400, Math.round((W * (n - s)) / (e - w))));
  const gibsUrl = (l: Layer) => {
    const part = (a: number, b: number, width: number) =>
      `https://gibs.earthdata.nasa.gov/wms/epsg4326/best/wms.cgi?SERVICE=WMS&REQUEST=GetMap&VERSION=1.3.0&LAYERS=${l.id}&CRS=EPSG:4326&BBOX=${s},${a},${n},${b}&WIDTH=${width}&HEIGHT=${H}&FORMAT=image/png&TRANSPARENT=true${l.daily ? `&TIME=${date}` : ""}`;
    if (e <= 180) return [{ url: part(w, e, W), left: 0, width: 100 }];
    const f = (180 - w) / (e - w); // split requests at the date line
    return [
      { url: part(w, 180, Math.round(W * f)), left: 0, width: f * 100 },
      { url: part(-180, e - 360, Math.round(W * (1 - f))), left: f * 100, width: (1 - f) * 100 },
    ];
  };
  const place = (b: Box) => {
    let [bw, , be] = b;
    if (bw < w - 180) { bw += 360; be += 360; }
    return { left: `${((bw - w) / (e - w)) * 100}%`, width: `${((be - bw) / (e - w)) * 100}%`, top: `${((n - b[3]) / (n - s)) * 100}%`, height: `${((b[3] - b[1]) / (n - s)) * 100}%` };
  };
  const patch = (id: string, p: Partial<Layer>) => setLayers((ls) => ls.map((l) => (l.id === id ? { ...l, ...p } : l)));
  const move = (id: string, d: number) => setLayers((ls) => {
    const i = ls.findIndex((l) => l.id === id), j = i + d;
    if (j < 0 || j >= ls.length) return ls;
    const c = [...ls];
    [c[i], c[j]] = [c[j], c[i]];
    return c;
  });
  const applyBox = (b: Box) => { setBox(b); setDraft(b.join(", ")); setItems([]); };
  const parseBox = (t: string): Box | null => {
    const v = t.split(/[,\s]+/).filter(Boolean).map(Number);
    return v.length === 4 && v.every(Number.isFinite) && v[2] > v[0] && v[3] > v[1] && v[2] - v[0] <= 360 && v[1] >= -90 && v[3] <= 90 ? (v as Box) : null;
  };

  async function search() {
    setMsg("查询中…");
    setItems([]);
    const wrap = (x: number) => (x > 180 ? x - 360 : x);
    const r = await fetch(`/api/scenes?collection=${collection}&bbox=${wrap(w)},${s},${wrap(e)},${n}&date=${date}`);
    const j = await r.json();
    if (!r.ok) return setMsg(j.error ?? "查询失败");
    setItems(j.items);
    setMsg(j.items.length ? "" : "该范围和日期前 45 天内没有场景");
  }
  function addScene(it: Item) {
    const spec = BANDS[collection].find((b) => b.value === band) ?? BANDS[collection][0];
    const src = `https://planetarycomputer.microsoft.com/api/data/v1/item/bbox/${box.join(",")}/${W}x${H}.png?collection=${collection}&item=${it.id}&${spec.extra}&nodata=0`;
    const id = `${it.id}:${spec.value}:${box.join(",")}`;
    setLayers((l) => [...l.filter((x) => x.id !== id), { id, label: `${it.platform} ${spec.label} ${it.time.slice(0, 10)}`, kind: "pc", on: true, opacity: 1, blend: "normal", src, box }]);
  }
  function upload(file: File) {
    const b = parseBox(upBox);
    if (!b) return setMsg("上传图层范围无效（西, 南, 东, 北）");
    const src = URL.createObjectURL(file);
    setLayers((l) => [...l, { id: src, label: `本地图像 ${file.name}`, kind: "upload", on: true, opacity: 0.8, blend: "normal", src, box: b }]);
    setMsg("已叠加本地图像（按等经纬度处理，仅在浏览器内，不上传服务器）");
  }
  async function save() {
    const on = layers.filter((l) => l.on && (l.kind === "gibs" || l.kind === "band")).map((l) => [l.id, l.opacity, l.blend]);
    const name = `${date} · ${box.join(",")} · ${on.length} 层`;
    const r = await fetch("/api/views", { method: "POST", headers: { "content-type": "application/json" }, body: JSON.stringify({ name, config: { box, date, on } }) });
    setMsg(r.ok ? "视图已保存到数据库" : "保存失败");
    loadViews();
  }
  function restore(c: (typeof views)[number]["config"]) {
    applyBox(c.box);
    setDate(c.date);
    setLayers((ls) => ls.map((l) => {
      const hit = c.on.find((o) => o[0] === l.id);
      return hit ? { ...l, on: true, opacity: hit[1], blend: hit[2] } : { ...l, on: false };
    }));
  }

  return (
    <div className="grid gap-4 lg:grid-cols-[360px_1fr]">
      <aside className="space-y-3 text-sm">
        <div className="card space-y-2">
          <div className="flex flex-wrap gap-1">
            {Object.entries(REGIONS).map(([k, v]) => <button key={k} className="btn !px-2 !py-1 text-xs" onClick={() => applyBox(v)}>{k}</button>)}
          </div>
          <div className="flex gap-2">
            <input aria-label="范围 西,南,东,北" className="field flex-1" value={draft} onChange={(ev) => setDraft(ev.target.value)} />
            <button className="btn" onClick={() => { const b = parseBox(draft); if (b) applyBox(b); else setMsg("范围无效（西, 南, 东, 北）"); }}>应用</button>
          </div>
          <label className="flex items-center gap-2">日期（极轨日产品）<input type="date" className="field" value={date} onChange={(ev) => setDate(ev.target.value)} /></label>
        </div>
        <div className="card max-h-[46vh] space-y-2 overflow-auto">
          <p className="font-semibold text-slate-200">图层（列表靠下的盖在上面）</p>
          {layers.map((l) => (
            <div key={l.id} className="border-b border-slate-800 pb-1">
              <div className="flex items-center gap-2">
                <input aria-label={l.label} type="checkbox" checked={l.on} onChange={() => patch(l.id, { on: !l.on })} />
                <span className="flex-1 truncate" title={l.label}>{l.label}{l.kind === "band" && ` · ${bandTime.slice(0, 16)}`}</span>
                <button aria-label="下移一层" onClick={() => move(l.id, -1)}>↑</button>
                <button aria-label="上移一层" onClick={() => move(l.id, 1)}>↓</button>
              </div>
              {l.on && (
                <div className="mt-1 flex items-center gap-2">
                  <input aria-label="不透明度" type="range" min={0} max={1} step={0.05} value={l.opacity} onChange={(ev) => patch(l.id, { opacity: +ev.target.value })} className="flex-1" />
                  <select aria-label="混合方式" className="field !py-0 text-xs" value={l.blend} onChange={(ev) => patch(l.id, { blend: ev.target.value })}>
                    {["normal", "multiply", "screen", "overlay", "difference", "lighten"].map((b) => <option key={b}>{b}</option>)}
                  </select>
                </div>
              )}
            </div>
          ))}
        </div>
        <div className="card space-y-2">
          <p className="font-semibold text-slate-200">Sentinel / Landsat 单波段（当前范围）</p>
          <div className="flex gap-2">
            <select aria-label="数据集" className="field" value={collection} onChange={(ev) => { setCollection(ev.target.value); setBand(BANDS[ev.target.value][0].value); setItems([]); }}>
              <option value="sentinel-2-l2a">Sentinel-2</option>
              <option value="landsat-c2-l2">Landsat</option>
              <option value="sentinel-1-rtc">Sentinel-1</option>
            </select>
            <select aria-label="波段" className="field flex-1" value={band} onChange={(ev) => setBand(ev.target.value)}>
              {BANDS[collection].map((b) => <option key={b.value} value={b.value}>{b.label}</option>)}
            </select>
            <button className="btn" onClick={() => search().catch(() => setMsg("查询失败"))}>查找</button>
          </div>
          <p className="text-xs text-slate-500">小范围（如“北京周边”）看得最清楚。</p>
          {items.map((it) => (
            <button key={it.id} className="block w-full rounded bg-slate-800 px-2 py-1 text-left text-xs hover:bg-slate-700" onClick={() => addScene(it)}>
              + {it.time.slice(0, 16).replace("T", " ")} · {it.platform}{it.cloud != null && ` · 云量 ${it.cloud.toFixed(0)}%`} · 约覆盖 {(it.coverage * 100).toFixed(0)}%
            </button>
          ))}
        </div>
        <div className="card space-y-2">
          <p className="font-semibold text-slate-200">FY-4B 或其他本地图像</p>
          <input aria-label="本地图像范围" className="field w-full" value={upBox} onChange={(ev) => setUpBox(ev.target.value)} />
          <input aria-label="选择图像" type="file" accept="image/*" onChange={(ev) => ev.target.files?.[0] && upload(ev.target.files[0])} />
          <p className="text-xs text-slate-500">FY-4B 原始数据需在 NSMC 注册下载；仓库里的 fy4b.py 可把 AGRI L1 HDF 转成这里可叠加的图和范围。</p>
        </div>
      </aside>
      <section className="space-y-2">
        <div className="relative isolate w-full overflow-hidden rounded-xl border border-slate-800 bg-slate-950" style={{ aspectRatio: `${e - w} / ${n - s}` }}>
          {layers.filter((l) => l.on).map((l) =>
            l.kind === "gibs" ? (
              <div key={l.id} className="absolute inset-0" style={{ opacity: l.opacity, mixBlendMode: l.blend as "normal" }}>
                {gibsUrl(l).map((p) => <img key={p.url} src={p.url} alt="" className="absolute top-0 h-full max-w-none" style={{ left: `${p.left}%`, width: `${p.width}%` }} />)}
              </div>
            ) : (
              <img key={l.id} src={l.src} alt={l.label} className="absolute max-w-none" style={{ ...place(l.box!), opacity: l.opacity, mixBlendMode: l.blend as "normal" }} />
            ),
          )}
        </div>
        <div className="flex flex-wrap items-center gap-2 text-sm">
          <button className="btn" onClick={() => save().catch(() => setMsg("保存失败"))}>保存当前视图</button>
          <span className="text-amber-300">{msg}</span>
        </div>
        {views.length > 0 && (
          <div className="flex flex-wrap gap-2 text-xs">
            {views.map((v) => (
              <span key={v.id} className="flex items-center gap-1 rounded bg-slate-800 px-2 py-1">
                <button onClick={() => restore(v.config)}>{v.name}</button>
                <button aria-label="删除" className="text-slate-500" onClick={() => fetch(`/api/views?id=${v.id}`, { method: "DELETE" }).then(loadViews)}>×</button>
              </span>
            ))}
          </div>
        )}
        <p className="text-xs text-slate-500">影像来自 NASA GIBS 与 Microsoft Planetary Computer（实时请求）；本地波段图为 NOAA 开放数据处理结果。静止卫星“最新”图层在 GIBS 只保留近期时次；空白表示该日期或区域无覆盖。</p>
      </section>
    </div>
  );
}
