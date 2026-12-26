"use client";

import { useState, type FormEvent } from "react";
import { PRESETS, type Preset } from "@/lib/presets";

export type Row = {
  id: number; preset: string; amplitude: number; frequency: number;
  viscosity: number; critNorm: number; covered: boolean;
};

export default function Calculator({ initial }: { initial: Row[] }) {
  const [preset, setPreset] = useState<Preset>("taylorGreen");
  const [values, setValues] = useState({ amplitude: "3", frequency: "1", viscosity: "1" });
  const [rows, setRows] = useState(initial);
  const [error, setError] = useState("");
  const [busy, setBusy] = useState(false);

  async function submit(e: FormEvent) {
    e.preventDefault();
    setBusy(true);
    setError("");
    try {
      const res = await fetch("/api/checks", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({ preset, ...values }),
      });
      const data = await res.json();
      if (!res.ok) setError(data.error);
      else setRows(data);
    } catch {
      setError("请求失败，请重试。");
    } finally {
      setBusy(false);
    }
  }

  const field = "mt-1 w-full rounded-lg border border-slate-300 px-3 py-2";
  return (
    <div>
      <form onSubmit={submit} className="grid gap-3 sm:grid-cols-5 sm:items-end">
        <label className="text-sm sm:col-span-2">
          初值
          <select className={field} value={preset} onChange={(e) => setPreset(e.target.value as Preset)}>
            {Object.entries(PRESETS).map(([k, p]) => <option key={k} value={k}>{p.label}</option>)}
          </select>
        </label>
        {([["amplitude", "振幅 A"], ["frequency", "频率 m"], ["viscosity", "黏性 ν"]] as const).map(([k, label]) => (
          <label key={k} className="text-sm">
            {label}
            <input className={field} inputMode="decimal" value={values[k]}
              onChange={(e) => setValues({ ...values, [k]: e.target.value })} />
          </label>
        ))}
        <button disabled={busy} className="rounded-lg bg-slate-900 px-4 py-2 text-white disabled:opacity-50 sm:col-span-5">
          {busy ? "计算中…" : "检查是否落在小初值定理内"}
        </button>
      </form>
      <p className="mt-2 font-mono text-xs text-slate-500">u₀(x) = U(mx)，U = {PRESETS[preset].formula}</p>
      {error && <p className="mt-2 text-sm text-red-700">{error}</p>}
      <ul className="mt-4 divide-y divide-slate-200 text-sm">
        {rows.map((r) => (
          <li key={r.id} className="flex flex-wrap justify-between gap-2 py-2">
            <span>{PRESETS[r.preset as Preset]?.label} · A={r.amplitude} · m={r.frequency} · ν={r.viscosity}</span>
            <span className={r.covered ? "text-emerald-700" : "text-amber-700"}>
              ‖u₀‖₋₁={r.critNorm.toFixed(3)}，{r.covered ? "定理覆盖：整体光滑且唯一" : "定理不覆盖（不代表会爆破）"}
            </span>
          </li>
        ))}
      </ul>
    </div>
  );
}
