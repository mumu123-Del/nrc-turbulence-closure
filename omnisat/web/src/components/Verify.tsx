"use client";

import { useEffect, useState } from "react";

type Run = { id: number; createdAt: string; n: number; crpsWn3: number; crpsV1: number; crpsOmni2: number };

export default function Verify() {
  const [runs, setRuns] = useState<Run[]>([]);
  const [busy, setBusy] = useState(false);
  const [error, setError] = useState("");

  async function call(method: "GET" | "POST") {
    setBusy(true);
    try {
      const r = await fetch("/api/verify", { method });
      const body = await r.json();
      if (!r.ok) throw new Error(body.error);
      setRuns(body);
      setError("");
    } catch (e) {
      setError(e instanceof Error ? e.message : "请求失败");
    } finally {
      setBusy(false);
    }
  }
  useEffect(() => {
    fetch("/api/verify").then((r) => (r.ok ? r.json() : [])).then(setRuns).catch(() => {});
  }, []);

  return (
    <div className="rounded-xl border border-slate-800 bg-slate-900/60 p-4 text-sm">
      <button disabled={busy} onClick={() => call("POST")} className="rounded bg-emerald-600 px-4 py-2 font-semibold disabled:opacity-50">
        {busy ? "计算中…" : "在数据库里重新计算全部检验样本的 CRPS"}
      </button>
      {error && <p className="mt-2 text-rose-300">{error}</p>}
      <ul className="mt-3 space-y-1 tabular-nums">
        {runs.map((r) => (
          <li key={r.id}>
            #{r.id} · {new Date(r.createdAt).toISOString().slice(0, 19).replace("T", " ")} UTC · n={r.n} · WN3 {r.crpsWn3.toFixed(3)} · v1 {r.crpsV1.toFixed(3)} · OMNI-2 {r.crpsOmni2.toFixed(3)}
          </li>
        ))}
        {runs.length === 0 && <li className="text-slate-500">还没有验证记录。</li>}
      </ul>
    </div>
  );
}
