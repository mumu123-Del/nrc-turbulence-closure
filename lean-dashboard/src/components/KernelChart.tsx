import { G, LAMBDA, PREPRINT, aw } from "@/lib/ns";

const W = 760, H = 320, L = 52, B = 34, T = 16;
const xMax = 1.5, yMin = 0.33, yMax = 0.395;
const x = (t: number) => L + (t / xMax) * (W - L - 12);
const y = (v: number) => T + ((yMax - v) / (yMax - yMin)) * (H - T - B);

function path(f: (t: number) => number) {
  return Array.from({ length: 601 }, (_, i) => {
    const t = (i / 600) * xMax;
    return `${i ? "L" : "M"}${x(t).toFixed(1)},${y(Math.max(yMin, f(t))).toFixed(1)}`;
  }).join("");
}

export default function KernelChart() {
  return (
    <figure>
      <svg viewBox={`0 0 ${W} ${H}`} role="img" aria-label="逐对核与加入三角波后的核，除以 cosh t" className="w-full">
        {[0.34, 0.35, 0.36, 0.37, 0.38, 0.39].map((v) => (
          <g key={v}>
            <line x1={L} x2={W - 12} y1={y(v)} y2={y(v)} stroke="#1e293b" />
            <text x={L - 8} y={y(v) + 4} textAnchor="end" fontSize="11" fill="#94a3b8">{v.toFixed(2)}</text>
          </g>
        ))}
        {[0, 0.35, 0.7, 1.05, 1.4].map((t) => (
          <text key={t} x={x(t)} y={H - 12} textAnchor="middle" fontSize="11" fill="#94a3b8">{t}</text>
        ))}
        <text x={W - 14} y={H - 12} textAnchor="end" fontSize="11" fill="#94a3b8">t = |ln(|p|/|q|)|</text>
        <line x1={L} x2={W - 12} y1={y(PREPRINT)} y2={y(PREPRINT)} stroke="#fb7185" strokeDasharray="6 5" />
        <line x1={L} x2={W - 12} y1={y(LAMBDA)} y2={y(LAMBDA)} stroke="#34d399" strokeDasharray="6 5" />
        <path d={path((t) => G(t) / Math.cosh(t))} fill="none" stroke="#fb7185" strokeWidth="2.5" />
        <path d={path((t) => (G(t) + aw(t)) / Math.cosh(t))} fill="none" stroke="#34d399" strokeWidth="2.5" />
      </svg>
      <figcaption className="mt-3 flex flex-wrap gap-x-8 gap-y-1 text-sm text-slate-400">
        <span><b className="text-rose-400">红</b>：逐对核 ÷ cosh t，峰值 2/(3√3) ≈ 0.3849</span>
        <span><b className="text-emerald-400">绿</b>：加上正定三角波后，处处不超过 47/125 = 0.376</span>
      </figcaption>
    </figure>
  );
}
