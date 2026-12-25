import KernelChart from "@/components/KernelChart";
import Lab from "@/components/Lab";

const proofs = [
  ["逐对估计（平方平均形式）", "paired_sq", "Pair.lean"],
  ["‖P(u·∇u)‖₋₁ ≤ (47/125)‖u‖₋₁‖u‖₁", "nonlinear_bound", "Integrated.lean"],
  ["Galerkin 整体解与能量相消", "galerkin_exists", "Galerkin.lean"],
  ["与截断阶数无关的先验界", "apriori", "Apriori.lean"],
  ["完整方程的整体解", "global_solution", "Global.lean"],
];

export default function HomePage() {
  return (
    <main className="min-h-screen bg-slate-950 px-5 py-12 text-slate-100">
      <div className="mx-auto max-w-4xl space-y-14">
        <header>
          <p className="text-sm font-medium text-emerald-400">三维周期 Navier–Stokes · Lean 4 验证</p>
          <h1 className="mt-3 text-4xl font-semibold leading-tight">
            ‖u₀‖₋₁ &lt; (125/47) ν ≈ 2.66 ν 时，整体解存在
          </h1>
          <p className="mt-4 text-slate-400">
            u₀ 为环面 [0,2π]³ 上实值、无散、零均值、有限能量的初值，‖u‖₋₁ = Σ|û_k|/|k|。
          </p>
          <p className="mt-4 border-l-4 border-amber-400 pl-4 text-amber-100">
            这不是千禧年问题的解：它仍然是小初值定理。相对已知最好的通用常数（约 2.598）只提高约 2.4%。
            1/2 常数与逐对上界 2/(3√3) 来自已有文献。唯一性与光滑性没有在 Lean 中证明，本工作未经同行评审。
          </p>
        </header>

        <section>
          <h2 className="text-2xl font-semibold">为什么常数能降低</h2>
          <p className="mb-5 mt-3 leading-7 text-slate-400">
            最坏的逐对估计只在两个波长之比为 √2 时取到，而一个场里的所有频率对不可能同时处在这个比值上。
            在核上加一个正定函数（周期三角波）只会使双重求和变大，却把逐点上确界压低到 0.376。
          </p>
          <KernelChart />
        </section>

        <section>
          <h2 className="text-2xl font-semibold">实验台</h2>
          <p className="mb-5 mt-3 text-slate-400">
            服务器对所选的有限 Fourier 场精确做卷积（双精度），检验不等式并对照各个判据。
          </p>
          <Lab />
        </section>

        <section>
          <h2 className="text-2xl font-semibold">Lean 中已证明的内容</h2>
          <ul className="mt-4 divide-y divide-slate-800">
            {proofs.map(([text, name, file]) => (
              <li key={name} className="flex flex-wrap justify-between gap-2 py-3">
                <span>{text}</span>
                <code className="text-sm text-slate-400">{name} · {file}</code>
              </li>
            ))}
          </ul>
          <p className="mt-4 text-sm text-slate-400">
            无 sorry，仅使用 propext、Classical.choice、Quot.sound。源码与复核脚本：
            <a className="text-emerald-400 underline" href="https://github.com/mumu123-Del/nrc-turbulence-closure/tree/folk/lean">GitHub 仓库 lean/ 目录</a>。
          </p>
        </section>
      </div>
    </main>
  );
}
