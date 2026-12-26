import { desc } from "drizzle-orm";
import { db } from "@/db";
import { checks } from "@/db/schema";
import Calculator from "@/components/Calculator";

export const dynamic = "force-dynamic";

const THEOREMS = [
  ["uniqueness_physical", "任意大小初值：经典周期解唯一"],
  ["navierStokes_small", "(47/125)‖u₀‖₋₁ < ν 时存在整体光滑解（此前已完成）"],
  ["continuation", "有限时间内降到阈值以下的解可延拓为整体光滑解"],
  ["global_reaches_small", "每个整体光滑解最终都会降到阈值以下"],
  ["global_iff_reaches_small", "整体光滑解存在 ⇔ 有限时间命题"],
  ["feffermanB1_iff", "Clay 命题 (B) ⇔ 每个初值都满足该有限时间命题"],
];

export default async function HomePage() {
  const rows = await db.select().from(checks).orderBy(desc(checks.id)).limit(10);
  return (
    <main className="mx-auto max-w-3xl space-y-6 px-4 py-10">
      <header>
        <h1 className="text-3xl font-semibold">三维 Navier–Stokes：Lean 验证进展</h1>
        <p className="mt-3 rounded-xl border border-amber-300 bg-amber-50 p-4 text-amber-900">
          <strong>千禧年问题尚未解决。</strong>
          下面的等价定理把问题改写成有限时间形式，但没有降低它的难度；续延论证本身是经典数学，这里的工作是形式化。
        </p>
      </header>
      <section className="rounded-2xl bg-white p-6 shadow">
        <h2 className="text-lg font-semibold">已由 Lean 检查的定理</h2>
        <ul className="mt-3 space-y-3">
          {THEOREMS.map(([name, text]) => (
            <li key={name}>
              <code className="text-sm font-semibold break-all">NS.{name}</code>
              <p className="text-sm text-slate-600">{text}</p>
            </li>
          ))}
        </ul>
        <p className="mt-4 text-sm text-slate-500">
          源码与复查脚本：
          <a className="underline" href="https://github.com/mumu123-Del/nrc-turbulence-closure/tree/folk/lean">
            GitHub lean/ 目录
          </a>
          。本页是静态清单，不在网页里运行 Lean。
        </p>
      </section>
      <section className="rounded-2xl bg-white p-6 shadow">
        <h2 className="mb-3 text-lg font-semibold">小初值阈值计算器</h2>
        <Calculator initial={rows} />
        <p className="mt-3 text-xs text-slate-500">范数按解析公式用浮点数计算；阈值附近的结果请手工复核。</p>
      </section>
    </main>
  );
}
