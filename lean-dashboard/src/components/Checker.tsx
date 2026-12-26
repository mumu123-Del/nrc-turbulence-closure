"use client";

import { useEffect, useState } from "react";
import { analyse, CONSTANT, type Mode } from "@/lib/crit";

function taylorGreen(A: number): Mode[] {
  // (A sin x cos y cos z, -A cos x sin y cos z, 0)
  const ks: Mode["k"][] = [[1, 1, 1], [1, 1, -1], [1, -1, 1], [1, -1, -1]];
  return ks.map((k) => ({ k, a: [0, 0, 0], b: [A / 4, (-A * k[1]) / 4, 0] }));
}

const PRESETS: { name: string; modes: Mode[] }[] = [
  { name: "剪切流 sin x", modes: [{ k: [1, 0, 0], a: [0, 0, 0], b: [0, 1, 0] }] },
  { name: "Taylor–Green A=3", modes: taylorGreen(3) },
  {
    name: "ABC 流 A=B=C=1",
    modes: [
      { k: [0, 0, 1], a: [0, 1, 0], b: [1, 0, 0] },
      { k: [1, 0, 0], a: [0, 0, 1], b: [0, 1, 0] },
      { k: [0, 1, 0], a: [1, 0, 0], b: [0, 0, 1] },
    ],
  },
];

type Row = { id: number; name: string; nu: number; critNorm: number; covered: boolean };

const toText = (modes: Mode[]) => modes.map((m) => [...m.k, ...m.a, ...m.b].join(" ")).join("\n");

function fromText(text: string): Mode[] | null {
  const lines = text.split("\n").map((l) => l.trim()).filter(Boolean);
  const out: Mode[] = [];
  for (const line of lines) {
    const v = line.split(/[\s,]+/).map(Number);
    if (v.length !== 9 || v.some((x) => !Number.isFinite(x)) || v.slice(0, 3).some((x) => !Number.isInteger(x))) return null;
    out.push({ k: [v[0], v[1], v[2]], a: [v[3], v[4], v[5]], b: [v[6], v[7], v[8]] });
  }
  return out.length && out.length <= 64 ? out : null;
}

export default function Checker() {
  const [name, setName] = useState(PRESETS[1].name);
  const [text, setText] = useState(toText(PRESETS[1].modes));
  const [nu, setNu] = useState("1");
  const [rows, setRows] = useState<Row[]>([]);
  const [error, setError] = useState("");

  const modes = fromText(text);
  const result = modes ? analyse(modes) : null;
  const n = Number(nu);
  const covered = result && n > 0 ? CONSTANT * result.crit < n : null;

  const load = () =>
    fetch("/api/checks")
      .then((r) => r.json())
      .then(setRows)
      .catch(() => setError("无法读取记录"));
  useEffect(() => {
    load();
  }, []);

  async function save() {
    setError("");
    const res = await fetch("/api/checks", {
      method: "POST",
      headers: { "content-type": "application/json" },
      body: JSON.stringify({ name, nu: n, modes }),
    });
    if (!res.ok) setError((await res.json()).error ?? "保存失败");
    else await load();
  }

  return (
    <div className="grid gap-6 lg:grid-cols-2">
      <div className="space-y-3">
        <div className="flex flex-wrap gap-2">
          {PRESETS.map((p) => (
            <button
              key={p.name}
              onClick={() => {
                setName(p.name);
                setText(toText(p.modes));
              }}
              className="rounded-full border border-slate-700 px-3 py-1 text-sm hover:border-cyan-400"
            >
              {p.name}
            </button>
          ))}
        </div>
        <label className="block text-sm text-slate-400">
          每行一个模态：k₁ k₂ k₃ a₁ a₂ a₃ b₁ b₂ b₃，u₀ = Σ a·cos(k·x) + b·sin(k·x)
          <textarea
            value={text}
            onChange={(e) => setText(e.target.value)}
            rows={6}
            className="mt-1 w-full rounded-lg border border-slate-700 bg-slate-900 p-3 font-mono text-sm text-slate-100"
          />
        </label>
        <div className="flex flex-wrap items-end gap-3">
          <label className="text-sm text-slate-400">
            名称
            <input value={name} onChange={(e) => setName(e.target.value)} className="mt-1 block rounded-lg border border-slate-700 bg-slate-900 px-3 py-2 text-slate-100" />
          </label>
          <label className="text-sm text-slate-400">
            黏性 ν
            <input value={nu} onChange={(e) => setNu(e.target.value)} inputMode="decimal" className="mt-1 block w-28 rounded-lg border border-slate-700 bg-slate-900 px-3 py-2 text-slate-100" />
          </label>
          <button onClick={save} disabled={covered === null} className="rounded-lg bg-cyan-500 px-4 py-2 font-medium text-slate-950 disabled:opacity-40">
            保存判定
          </button>
        </div>
        {error && <p className="text-sm text-rose-400">{error}</p>}
      </div>
      <div className="space-y-4">
        <div className="rounded-xl border border-slate-800 bg-slate-900 p-5">
          {!result || covered === null ? (
            <p className="text-slate-400">请输入合法的模态和 ν &gt; 0。</p>
          ) : (
            <>
              <p className="font-mono text-sm text-slate-300">
                ‖u₀‖₋₁ = {result.crit.toPrecision(5)}，(47/125)‖u₀‖₋₁ = {(CONSTANT * result.crit).toPrecision(5)}
              </p>
              <p className={`mt-2 text-xl font-semibold ${covered ? "text-emerald-400" : "text-amber-400"}`}>
                {covered ? "定理覆盖：整体光滑解存在" : "定理不覆盖：本仓库对此初值没有结论"}
              </p>
              {!covered && <p className="mt-1 text-sm text-slate-400">这不表示解会爆破。取 ν &gt; {(CONSTANT * result.crit).toPrecision(5)} 即可覆盖。</p>}
              {result.projected && <p className="mt-1 text-sm text-amber-300">输入含散度部分，已做 Leray 投影，下面的结论针对投影后的场。</p>}
              <p className="mt-2 text-xs text-slate-500">此处为浮点计算，仅作演示，不是 Lean 证明。</p>
            </>
          )}
        </div>
        <ul className="divide-y divide-slate-800 rounded-xl border border-slate-800 text-sm">
          {rows.length === 0 && <li className="p-3 text-slate-500">还没有保存的记录。</li>}
          {rows.map((r) => (
            <li key={r.id} className="flex justify-between gap-3 p-3">
              <span>{r.name}</span>
              <span className="font-mono text-slate-400">
                ν={r.nu} ‖u₀‖={r.critNorm.toPrecision(4)} <b className={r.covered ? "text-emerald-400" : "text-amber-400"}>{r.covered ? "覆盖" : "未覆盖"}</b>
              </span>
            </li>
          ))}
        </ul>
      </div>
    </div>
  );
}
