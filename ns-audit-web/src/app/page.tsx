import { db } from "@/db";
import { claims, reviews } from "@/db/schema";
import { ensureSeed, statusLabel, type Status } from "@/lib/claims";
import { asc, desc } from "drizzle-orm";
import { addReview } from "./actions";

export const dynamic = "force-dynamic";

const badge: Record<Status, string> = {
  checked: "bg-emerald-400/15 text-emerald-300 ring-emerald-400/30",
  external: "bg-sky-400/15 text-sky-300 ring-sky-400/30",
  conditional: "bg-amber-400/15 text-amber-300 ring-amber-400/30",
  open: "bg-rose-400/15 text-rose-300 ring-rose-400/30",
};

const chain = [
  { text: "数值证书满足条件", note: "未公开，无法检查", tone: "border-dashed border-amber-400/60" },
  { text: "环面无外力爆破", note: "上游 Lean，本仓库未编译", tone: "border-amber-400/40" },
  { text: "整体正则性 (B) 为假", note: "这一步由本仓库 Lean 检查", tone: "border-emerald-400/60" },
];

export default async function HomePage() {
  await ensureSeed();
  const [items, notes] = await Promise.all([
    db.select().from(claims).orderBy(asc(claims.position)),
    db.select().from(reviews).orderBy(desc(reviews.createdAt)).limit(100),
  ]);

  return (
    <main className="mx-auto max-w-4xl px-5 py-12">
      <p className="text-sm tracking-widest text-slate-400">三维 NAVIER–STOKES · 2026 年 12 月</p>
      <h1 className="mt-2 text-3xl font-semibold text-white sm:text-4xl">证明审计台</h1>
      <p className="mt-4 rounded-xl border border-rose-400/30 bg-rose-400/10 p-4 text-rose-100">
        整体正则性问题<strong>没有</strong>在这里被解决。而且有一项尚未核实的声称认为它是假的（无外力解可以爆破）。
      </p>

      <h2 className="mt-10 text-lg font-semibold text-white">证据链停在哪里</h2>
      <ol className="mt-3 flex flex-col items-stretch gap-2 sm:flex-row sm:items-center">
        {chain.map((step, i) => (
          <li key={step.text} className="flex flex-1 flex-col items-center gap-2 sm:flex-row">
            {i > 0 && <span className="rotate-90 text-slate-500 sm:rotate-0">⇒</span>}
            <div className={`w-full flex-1 rounded-xl border-2 p-3 ${step.tone}`}>
              <div className="font-medium text-white">{step.text}</div>
              <div className="text-xs text-slate-400">{step.note}</div>
            </div>
          </li>
        ))}
      </ol>

      <h2 className="mt-10 text-lg font-semibold text-white">各项声明</h2>
      <div className="mt-3 space-y-3">
        {items.map((c) => {
          const status = c.status as Status;
          const mine = notes.filter((n) => n.claimId === c.id);
          return (
            <article key={c.id} className="rounded-2xl border border-white/10 bg-white/5 p-5">
              <div className="flex flex-wrap items-center justify-between gap-2">
                <span className="text-xs text-slate-400">{c.line}</span>
                <span className={`rounded-full px-3 py-1 text-xs ring-1 ${badge[status]}`}>
                  {statusLabel[status]}
                </span>
              </div>
              <h3 className="mt-2 font-semibold text-white">{c.title}</h3>
              <p className="mt-2 rounded-lg bg-black/30 px-3 py-2 font-mono text-sm text-slate-200">
                {c.statement}
              </p>
              <p className="mt-2 text-sm leading-6 text-slate-300">{c.detail}</p>
              <a href={c.source} target="_blank" rel="noreferrer" className="mt-2 inline-block text-sm text-sky-300 underline">
                来源
              </a>
              <details className="mt-3">
                <summary className="cursor-pointer text-sm text-slate-400">核验记录（{mine.length}）</summary>
                <ul className="mt-2 space-y-2">
                  {mine.map((n) => (
                    <li key={n.id} className="rounded-lg border border-white/10 p-2 text-sm text-slate-200">
                      <span className="text-slate-400">
                        {n.reviewer} · {n.createdAt.toISOString().slice(0, 10)}
                      </span>
                      <div className="whitespace-pre-wrap">{n.note}</div>
                    </li>
                  ))}
                </ul>
                <form action={addReview} className="mt-3 grid gap-2 sm:grid-cols-[10rem_1fr_auto]">
                  <input type="hidden" name="claimId" value={c.id} />
                  <input name="reviewer" required maxLength={60} placeholder="署名" aria-label="署名" className="rounded-lg border border-white/15 bg-black/30 px-3 py-2 text-sm" />
                  <input name="note" required maxLength={1000} placeholder="你检查了什么、结果如何" aria-label="核验内容" className="rounded-lg border border-white/15 bg-black/30 px-3 py-2 text-sm" />
                  <button className="rounded-lg bg-sky-500 px-4 py-2 text-sm font-medium text-slate-950">记录</button>
                </form>
              </details>
            </article>
          );
        })}
      </div>
      <p className="mt-8 text-xs text-slate-500">访客记录未经审核，不代表本仓库结论。</p>
    </main>
  );
}
