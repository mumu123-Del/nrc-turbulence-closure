import Lab from "@/components/Lab";

const repo = "https://github.com/mumu123-Del/nrc-turbulence-closure/tree/folk/lean";

const theorems = [
  ["存在", "global_solution", "实值、无散、有限能量的初值有整体解"],
  ["唯一", "uniqueness", "在 L^∞X⁻¹ ∩ L¹X¹ 类中唯一；这一条对任意大小的初值成立"],
  ["解析", "gevrey_apriori", "t > 0 时解析半径至少为 (d/2)·√(t/ν)"],
  ["光滑", "global_regularity", "t > 0 时 Σ|p|ⁿ|u_p(t)| 对每个 n 有限"],
];

export default function HomePage() {
  return (
    <main className="min-h-screen bg-stone-50 px-5 py-12 text-stone-900">
      <div className="mx-auto max-w-4xl space-y-12">
        <header>
          <p className="text-sm font-medium text-teal-800">三维周期 Navier–Stokes · Lean 4</p>
          <h1 className="mt-3 text-3xl font-semibold leading-snug sm:text-4xl">
            ‖u₀‖₋₁ &lt; (125/47) ν 时，解整体存在、唯一且光滑
          </h1>
          <p className="mt-4 leading-7 text-stone-600">
            环面 [0,2π]³ 上零均值无散初值，‖u‖₋₁ = Σ|û_k|/|k|。记 d = ν − (47/125)‖u₀‖₋₁。
          </p>
          <p className="mt-4 border-l-4 border-amber-600 pl-4 leading-7 text-stone-700">
            这不是千禧年问题的解：大初值完全没有触及。小初值下的存在、唯一和 √t 解析半径是经典结果
            （Lei–Lin；Bae）。这里的增量是门槛约 2.66ν（此前文献约 2.60ν），并且全部由 Lean 检查。未经同行评审。
          </p>
        </header>

        <section>
          <h2 className="text-2xl font-semibold">机器验证的定理</h2>
          <dl className="mt-4 divide-y divide-stone-200 border-y border-stone-200">
            {theorems.map(([title, name, text]) => (
              <div key={name} className="grid gap-1 py-3 sm:grid-cols-[4rem_1fr_12rem]">
                <dt className="font-semibold">{title}</dt>
                <dd className="text-stone-700">{text}</dd>
                <dd className="text-sm text-stone-500 sm:text-right"><code>{name}</code></dd>
              </div>
            ))}
          </dl>
          <p className="mt-3 text-sm text-stone-600">
            无 sorry，公理仅 propext、Classical.choice、Quot.sound。
            <a className="ml-1 text-teal-800 underline" href={repo}>查看源码与复查脚本</a>
          </p>
        </section>

        <section>
          <h2 className="text-2xl font-semibold">解析性为什么不损失常数</h2>
          <p className="mt-3 leading-7 text-stone-700">
            非线性估计实际控制的是逐对范数之和。给每个模态乘上偶的、次可乘的权重 e^(η|p|) 后，
            加权场仍是实值无散场，于是同一个 47/125 直接适用；权重随时间增长带来的项由耗散吸收。
          </p>
        </section>

        <section>
          <h2 className="text-2xl font-semibold">对照上界做一次数值实验</h2>
          <p className="mb-5 mt-3 text-stone-600">
            服务器积分截断系统，比较解析加权范数与定理给出的上界。
          </p>
          <Lab />
        </section>
      </div>
    </main>
  );
}
