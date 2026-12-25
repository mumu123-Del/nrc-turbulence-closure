"use client";

import { useCallback, useEffect, useState, type FormEvent } from "react";

type Row = {
  id: number; family: string; seed: number; amplitude: number; viscosity: number;
  modes: number; criticalNorm: number; ratio: number;
};

const names: Record<string, string> = {
  random: "随机场", "taylor-green": "Taylor–Green", shear: "剪切流", "two-shell": "双壳层随机场",
};
const thresholds = [
  { label: "Lei–Lin 2011", value: 1 },
  { label: "对称化乘子", value: 2 },
  { label: "arXiv 2612.05338", value: (3 * Math.sqrt(3)) / 2 },
  { label: "本工作 125/47", value: 125 / 47 },
];
const field = "mt-1 w-full rounded-lg border border-slate-700 bg-slate-950 px-3 py-2 text-slate-100 focus:border-emerald-400 focus:outline-none";

export default function Lab() {
  const [form, setForm] = useState({ family: "random", seed: "7", amplitude: "0.1", viscosity: "1" });
  const [rows, setRows] = useState<Row[]>([]);
  const [current, setCurrent] = useState<Row | null>(null);
  const [error, setError] = useState("");
  const [busy, setBusy] = useState(false);

  const load = useCallback(async () => {
    const res = await fetch("/api/checks");
    const data = await res.json();
    if (res.ok) setRows(data.rows);
    else setError(data.error);
  }, []);

  useEffect(() => {
    load().catch(() => setError("网络错误"));
  }, [load]);

  async function submit(e: FormEvent) {
    e.preventDefault();
    setBusy(true);
    setError("");
    try {
      const res = await fetch("/api/checks", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify(form),
      });
      const data = await res.json();
      if (!res.ok) setError(data.error);
      else {
        setCurrent(data.row);
        await load();
      }
    } catch {
      setError("网络错误");
    } finally {
      setBusy(false);
    }
  }

  const set = (key: keyof typeof form) => (e: { target: { value: string } }) =>
    setForm({ ...form, [key]: e.target.value });

  return (
    <div className="space-y-6">
      <form onSubmit={submit} className="grid gap-4 sm:grid-cols-5 sm:items-end">
        <label className="text-sm text-slate-400">初值类型
          <select className={field} value={form.family} onChange={set("family")}>
            {Object.entries(names).map(([k, v]) => <option key={k} value={k}>{v}</option>)}
          </select>
        </label>
        <label className="text-sm text-slate-400">随机种子
          <input className={field} type="number" min="1" value={form.seed} onChange={set("seed")} />
        </label>
        <label className="text-sm text-slate-400">振幅 A
          <input className={field} type="number" step="any" min="0" value={form.amplitude} onChange={set("amplitude")} />
        </label>
        <label className="text-sm text-slate-400">黏性 ν
          <input className={field} type="number" step="any" min="0" value={form.viscosity} onChange={set("viscosity")} />
        </label>
        <button disabled={busy} className="rounded-lg bg-emerald-400 px-4 py-2 font-semibold text-slate-950 hover:bg-emerald-300 disabled:opacity-50">
          {busy ? "计算中…" : "计算并记录"}
        </button>
      </form>
      {error && <p role="alert" className="text-rose-400">{error}</p>}
      {current && (
        <div className="rounded-xl border border-slate-700 p-5">
          <p className="text-slate-300">
            ‖u₀‖₋₁/ν = <b className="text-2xl text-white">{(current.criticalNorm / current.viscosity).toFixed(3)}</b>
            <span className="ml-6">‖P(u·∇u)‖₋₁ ÷ (‖u‖₋₁‖u‖₁) = <b className="text-white">{current.ratio.toFixed(4)}</b> ≤ 0.376</span>
          </p>
          <ul className="mt-3 flex flex-wrap gap-2 text-sm">
            {thresholds.map((t) => {
              const ok = current.criticalNorm < t.value * current.viscosity;
              return (
                <li key={t.label} className={`rounded-full border px-3 py-1 ${ok ? "border-emerald-500 text-emerald-300" : "border-slate-700 text-slate-500"}`}>
                  {ok ? "✓ 适用" : "✗ 不适用"} · {t.label}
                </li>
              );
            })}
          </ul>
          <p className="mt-3 text-xs text-slate-500">“不适用”只表示该判据给不出结论，不表示解会爆破。</p>
        </div>
      )}
      <div className="overflow-x-auto">
        <table className="w-full text-left text-sm">
          <thead className="text-slate-500">
            <tr>{["类型", "种子", "A", "ν", "模态数", "‖u₀‖₋₁/ν", "非线性比值"].map((h) => <th key={h} className="py-2 pr-4 font-medium">{h}</th>)}</tr>
          </thead>
          <tbody className="text-slate-300">
            {rows.map((r) => (
              <tr key={r.id} className="border-t border-slate-800">
                <td className="py-2 pr-4">{names[r.family] ?? r.family}</td>
                <td className="pr-4">{r.seed}</td>
                <td className="pr-4">{r.amplitude}</td>
                <td className="pr-4">{r.viscosity}</td>
                <td className="pr-4">{r.modes}</td>
                <td className="pr-4">{(r.criticalNorm / r.viscosity).toFixed(3)}</td>
                <td>{r.ratio.toFixed(4)}</td>
              </tr>
            ))}
          </tbody>
        </table>
        {!rows.length && <p className="py-4 text-sm text-slate-500">还没有记录。</p>}
      </div>
    </div>
  );
}
