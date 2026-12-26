const results = [
  {
    name: "beltrami_solution / abc_global",
    title: "任意振幅的整体经典解",
    math: "curl u₀ = κu₀  ⇒  u = e^(−νκ²t) u₀，P = −e^(−2νκ²t)|u₀|²/2",
    limit: "非线性项是纯梯度，被压强抵消，问题实际上是线性的。对一般大初值没有信息。",
    status: "编译通过",
  },
  {
    name: "classical_unique1 / beltrami_unique",
    title: "逐点唯一性（周期 1，ν ≥ 0）",
    math: "u(0) = v(0)  ⇒  u(t) = v(t)，t ≥ 0",
    limit: "只针对光滑经典解，不涉及弱解，也不涉及存在性。",
    status: "编译通过",
  },
  {
    name: "aposteriori_L2_explicit",
    title: "后验 L² 误差界（显式常数）",
    math: "|∂ⱼvᵢ| ≤ K/3  ⇒  ‖u(T)−v(T)‖² ≤ e^((2K+1)T) (‖u₀−v(0)‖² + ∫∫|R|²)",
    limit: "前提是真解 u 存在，所以不是存在定理。常数很粗，长时间上界会很差。",
    status: "编译通过",
  },
  {
    name: "feffermanB1_curlEigen / feffermanB1_abc",
    title: "接回千禧年命题 (B) 的定义",
    math: "对上述特殊初值族，IsSolution1 有解",
    limit: "针对从源文件逐字抽出的定义检查；本页生成时完整傅里叶链尚未编译到这一步。",
    status: "定义副本检查",
  },
];

export default function App() {
  return (
    <main className="min-h-screen bg-slate-950 px-5 py-12 text-slate-200">
      <div className="mx-auto max-w-3xl">
        <p className="text-sm text-slate-400">nrc-turbulence-closure · folk 分支 · lean/</p>
        <h1 className="mt-2 text-3xl font-bold text-white">三维 Navier–Stokes 的 Lean 验证进展</h1>
        <div className="mt-6 rounded-lg border border-amber-500/50 bg-amber-500/10 p-4 text-amber-100">
          <b>千禧年问题没有解决。</b>任意光滑大初值的整体正则性仍是开放问题。下面的数学结论都是经典结果，
          新增的部分是机器检查过的形式化。
        </div>
        <div className="mt-3 rounded-lg border border-slate-700 bg-slate-900 p-4 text-sm text-slate-300">
          外部动态（本页作者未复核）：Alpöge 与 Buckmaster 于 2026-11-20 声称构造了无外力的有限时间爆破。
          其 Lean 部分是条件性的，所需数值证书在 11 月下旬尚未公开。如果该结论成立，整体正则性命题为假。
          详见仓库 docs/ns-status-2026-12.md。本页的定理与该声称不矛盾。
        </div>

        <div className="mt-8 space-y-5">
          {results.map((r) => (
            <section key={r.name} className="rounded-xl border border-slate-800 bg-slate-900 p-5">
              <div className="flex flex-wrap items-center justify-between gap-2">
                <h2 className="text-lg font-semibold text-white">{r.title}</h2>
                <span
                  className={`rounded-full px-3 py-1 text-xs ${
                    r.status === "编译通过" ? "bg-emerald-500/15 text-emerald-300" : "bg-sky-500/15 text-sky-300"
                  }`}
                >
                  {r.status}
                </span>
              </div>
              <code className="mt-1 block break-all text-xs text-slate-500">{r.name}</code>
              <p className="mt-3 overflow-x-auto rounded bg-slate-950 p-3 font-mono text-sm">{r.math}</p>
              <p className="mt-3 text-sm text-slate-400">限度：{r.limit}</p>
            </section>
          ))}
        </div>

        <h2 className="mt-10 text-xl font-semibold text-white">公理检查</h2>
        <p className="mt-2 text-sm text-slate-400">
          上述定理只依赖 propext、Classical.choice、Quot.sound，没有 sorry，没有自定义公理。
        </p>

        <h2 className="mt-8 text-xl font-semibold text-white">仍未完成</h2>
        <ul className="mt-2 list-disc space-y-1 pl-5 text-sm text-slate-300">
          <li>后验存在定理（从近似解推出真解存在）。这是交接清单的第 1 项。</li>
          <li>用区间或有理算术在 Lean 中检查具体大初值的数值证书。</li>
          <li>ℝ³ 情形（Clay 命题 (A)）。</li>
          <li>任意大初值的整体正则性，即千禧年问题本身。</li>
        </ul>

        <h2 className="mt-8 text-xl font-semibold text-white">复现</h2>
        <pre className="mt-2 overflow-x-auto rounded bg-slate-900 p-4 text-xs">{`cd lean && lake exe cache get
lake build NS.Large NS.Residual
lake env lean CheckPhys.lean
python3 stub_bridge_check.py && lake env lean BridgeStubCheck.lean`}</pre>
      </div>
    </main>
  );
}
