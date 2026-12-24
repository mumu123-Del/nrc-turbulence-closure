interface Sample {
  time: number;
  baseline: number;
  nrc: number;
}

const WIDTH = 720;
const HEIGHT = 300;
const LEFT = 44;
const RIGHT = 12;
const TOP = 14;
const BOTTOM = 34;
const THRESHOLD = 0.9;

function crossing(samples: Sample[], key: 'baseline' | 'nrc') {
  for (let i = 1; i < samples.length; i++) {
    const a = samples[i - 1][key];
    const b = samples[i][key];
    if (a >= THRESHOLD && b < THRESHOLD) {
      return samples[i - 1].time + ((a - THRESHOLD) / (a - b)) * (samples[i].time - samples[i - 1].time);
    }
  }
  return null;
}

export default function CorrelationChart({ samples, span, baselineLabel }: { samples: Sample[]; span: number; baselineLabel: string }) {
  const x = (t: number) => LEFT + (t / span) * (WIDTH - LEFT - RIGHT);
  const y = (c: number) => TOP + (1 - c) * (HEIGHT - TOP - BOTTOM);
  const path = (key: 'baseline' | 'nrc') => samples.map((s) => `${x(s.time).toFixed(1)},${y(s[key]).toFixed(1)}`).join(' ');
  const series = [
    { key: 'baseline' as const, label: baselineLabel, color: '#fcd34d' },
    { key: 'nrc' as const, label: '无反射级串闭合', color: '#7dd3fc' },
  ].map((s) => ({ ...s, end: crossing(samples, s.key) }));

  return (
    <figure className="min-w-0">
      <figcaption className="flex flex-wrap items-baseline justify-between gap-x-6 gap-y-1 text-[14px]">
        <span className="text-slate-200">涡度场与 DNS 的相关系数</span>
        <span className="flex flex-wrap gap-x-5 gap-y-1">
          {series.map((s) => (
            <span key={s.key} className="tabular-nums" style={{ color: s.color }}>
              {s.label}{s.end === null ? '' : `：有效时效 ${s.end.toFixed(2)}`}
            </span>
          ))}
        </span>
      </figcaption>
      <svg viewBox={`0 0 ${WIDTH} ${HEIGHT}`} className="mt-3 w-full" role="img" aria-label="两种闭合与 DNS 的相关系数随时间的变化">
        <clipPath id="correlation-area">
          <rect x={LEFT} y={0} width={WIDTH - LEFT} height={HEIGHT - BOTTOM} />
        </clipPath>
        {[0, 0.25, 0.5, 0.75, 1].map((c) => (
          <g key={c}>
            <line x1={LEFT} x2={WIDTH - RIGHT} y1={y(c)} y2={y(c)} stroke="#20304d" />
            <text x={LEFT - 8} y={y(c) + 4} textAnchor="end" fontSize="13" fill="#9fb0cc">{c}</text>
          </g>
        ))}
        {Array.from({ length: Math.floor(span) + 1 }, (_, t) => (
          <text key={t} x={x(t)} y={HEIGHT - 12} textAnchor="middle" fontSize="13" fill="#9fb0cc">{t}</text>
        ))}
        <line x1={LEFT} x2={WIDTH - RIGHT} y1={y(THRESHOLD)} y2={y(THRESHOLD)} stroke="#64748b" strokeDasharray="4 5" />
        <text x={LEFT + 6} y={y(THRESHOLD) + 17} fontSize="13" fill="#9fb0cc">有效阈值 0.9</text>
        {series.map((s) => (
          <g key={s.key} clipPath="url(#correlation-area)">
            <polyline points={path(s.key)} fill="none" stroke={s.color} strokeWidth="2.5" strokeLinejoin="round" />
            {s.end !== null && <circle cx={x(s.end)} cy={y(THRESHOLD)} r="5" fill="#080d18" stroke={s.color} strokeWidth="2.5" />}
          </g>
        ))}
      </svg>
    </figure>
  );
}
