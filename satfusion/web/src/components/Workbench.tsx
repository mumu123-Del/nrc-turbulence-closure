"use client";

import dynamic from "next/dynamic";
import { useState } from "react";
import Results from "./Results";

const loading = () => <p className="p-10 text-center text-slate-400">载入中…</p>;
const CloudScene = dynamic(() => import("./CloudScene"), { ssr: false, loading });
const Overlay = dynamic(() => import("./Overlay"), { ssr: false, loading });
const Globe = dynamic(() => import("./Globe"), { ssr: false, loading });
const AerosolScene = dynamic(() => import("./AerosolScene"), { ssr: false, loading });

const LearnedScene = dynamic(() => import("./LearnedScene"), { ssr: false, loading });
const ModelResults = dynamic(() => import("./ModelResults"), { ssr: false, loading });

const TABS = [
  ["learned", "东亚三维重构（训练模型）", LearnedScene],
  ["model", "模型检验", ModelResults],
  ["cloud", "双星立体云场", CloudScene],
  ["overlay", "多星波段叠加", Overlay],
  ["globe", "极轨卫星动图", Globe],
  ["aerosol", "细粒子气溶胶三维", AerosolScene],
  ["results", "立体检验（上一轮）", Results],
] as const;

export default function Workbench() {
  const [tab, setTab] = useState<string>("learned");
  const Current = TABS.find((t) => t[0] === tab)![2];
  return (
    <main className="mx-auto max-w-[1400px] px-4 py-5">
      <header className="mb-4 flex flex-wrap items-end justify-between gap-3">
        <div>
          <h1 className="text-2xl font-bold text-white">天目 SatFusion · 多星三维大气重构台</h1>
          <p className="text-sm text-slate-400">几何监督三维云网络 · 双星立体测云高 · 多源波段叠加 · 极轨轨道 · 分层气溶胶输送</p>
        </div>
        <nav className="flex flex-wrap gap-2" aria-label="功能页">
          {TABS.map(([id, label]) => (
            <button key={id} className={`btn ${tab === id ? "btn-on" : ""}`} aria-pressed={tab === id} onClick={() => setTab(id)}>{label}</button>
          ))}
        </nav>
      </header>
      <Current />
    </main>
  );
}
