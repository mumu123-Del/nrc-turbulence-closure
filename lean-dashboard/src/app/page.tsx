import Checker from "@/components/Checker";
import Lab from "@/components/Lab";

const DONE = [
  ["feffermanB_small", "千禧年命题 (B) 的原版形式（周期 1、无外力），限于满足小性条件的初值：存在 [0,∞)×ℝ³ 上 C^∞ 的周期解 (u, p)。"],
  ["navierStokes_small", "周期 2π 版本：只要 (47/125)‖u₀‖₋₁ < ν，从任意光滑周期无散初值出发有光滑解，平均速度可非零。"],
  ["navierStokes_large_viscosity", "任意光滑周期初值，在黏性足够大时都有整体光滑解。"],
  ["uniqueness", "傅里叶解类中的唯一性，对任意大小的初值成立。"],
  ["gevrey_apriori", "解析半径随 √t 增长的显式先验界。"],
];

export default function HomePage() {
  return (
    <main className="min-h-screen bg-slate-950 px-5 py-10 text-slate-100">
      <div className="mx-auto max-w-5xl space-y-10">
        <header>
          <p className="text-sm tracking-widest text-cyan-400">LEAN 4 · 三维周期 NAVIER–STOKES</p>
          <h1 className="mt-2 text-3xl font-semibold sm:text-4xl">小初值整体光滑解（机器验证）</h1>
          <div className="mt-5 rounded-xl border border-amber-500/40 bg-amber-500/10 p-4 text-amber-100">
            <b>千禧年问题没有被解决。</b>它要求对任意大的光滑初值给出结论；这里只覆盖满足小性条件的初值。小初值整体正则性是经典结果
            （Lei–Lin 2011 等），本仓库的工作是把常数改进到 47/125，并用 Lean 从定义到经典解完整检查。
          </div>
        </header>

        <section>
          <h2 className="mb-3 text-xl font-semibold">已证明（无 sorry，仅三条标准公理）</h2>
          <ul className="space-y-2">
            {DONE.map(([name, text]) => (
              <li key={name} className="rounded-xl border border-slate-800 bg-slate-900 p-4">
                <code className="text-cyan-300">NS.{name}</code>
                <p className="mt-1 text-sm text-slate-300">{text}</p>
              </li>
            ))}
          </ul>
        </section>

        <section className="rounded-xl border border-rose-500/30 p-4">
          <h2 className="text-xl font-semibold">未证明</h2>
          <p className="mt-2 text-sm text-slate-300">
            <code className="text-rose-300">NS.FeffermanB1</code> 只是写在 Lean 里的命题，没有证明。缺的是大初值下对所有时间有效的临界范数先验界，目前没有任何已知方法能给出它。
          </p>
        </section>

        <section>
          <h2 className="mb-3 text-xl font-semibold">初值判定器</h2>
          <Checker />
        </section>

        <section>
          <h2 className="mb-1 text-xl font-semibold">数值实验：与定理上界对照</h2>
          <p className="mb-3 text-sm text-slate-400">服务器积分截断系统（浮点演示，不是证明）。</p>
          <div className="rounded-2xl bg-stone-50 p-5 text-stone-900">
            <Lab />
          </div>
        </section>

        <footer className="text-sm text-slate-500">
          源码与交接文档：
          <a className="text-cyan-400 underline" href="https://github.com/mumu123-Del/nrc-turbulence-closure/tree/folk/lean">
            github.com/mumu123-Del/nrc-turbulence-closure
          </a>
          （分支 folk，目录 lean/）
        </footer>
      </div>
    </main>
  );
}
