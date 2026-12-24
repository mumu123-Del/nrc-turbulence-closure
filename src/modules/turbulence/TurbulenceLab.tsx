'use client';

import Link from 'next/link';
import { useEffect, useRef, useState } from 'react';
import { Pause, Play, RotateCcw } from 'lucide-react';
import { FLOWS, type FlowId } from '@/lib/turbulence/experiments';
import Benchmark from './Benchmark';
import CorrelationChart from './CorrelationChart';
import report from './benchmark.json';
import styles from './lab.module.css';
import {
  BASELINES, BASELINE_CUTOFF, DISPLAY_SIZE, DNS_GRID, LES_GRID, NRC_CUTOFF, VISCOSITY,
  type BaselineId, type FrameMessage, type FromWorker, type ModelStatus,
} from './protocol';

interface Sample {
  time: number;
  baseline: number;
  nrc: number;
}

type Phase = { kind: 'prepare'; progress: number } | { kind: 'running' } | { kind: 'done' } | { kind: 'error'; message: string };
type Status = Pick<FrameMessage, 'time' | 'span' | 'baseline' | 'nrc' | 'speed'>;

// Anticyclonic blue through the panel colour to cyclonic amber.
const PALETTE = (() => {
  const stops: [number, number, number, number][] = [
    [0, 186, 230, 253],
    [0.18, 56, 189, 248],
    [0.36, 12, 74, 110],
    [0.5, 10, 16, 30],
    [0.64, 120, 53, 15],
    [0.82, 245, 158, 11],
    [1, 254, 243, 199],
  ];
  const table = new Uint8ClampedArray(256 * 3);
  for (let i = 0; i < 256; i++) {
    const x = i / 255;
    const j = Math.max(1, stops.findIndex((s) => s[0] >= x));
    const [a, b] = [stops[j - 1], stops[j]];
    const f = (x - a[0]) / (b[0] - a[0]);
    for (let c = 0; c < 3; c++) table[3 * i + c] = a[c + 1] + f * (b[c + 1] - a[c + 1]);
  }
  return table;
})();

function paint(canvas: HTMLCanvasElement | null, field: Float32Array, scale: number) {
  const context = canvas?.getContext('2d');
  if (!context) return;
  const image = context.createImageData(DISPLAY_SIZE, DISPLAY_SIZE);
  for (let i = 0; i < field.length; i++) {
    const level = Math.max(0, Math.min(255, Math.round(127.5 + (127.5 * field[i]) / scale)));
    image.data[4 * i] = PALETTE[3 * level];
    image.data[4 * i + 1] = PALETTE[3 * level + 1];
    image.data[4 * i + 2] = PALETTE[3 * level + 2];
    image.data[4 * i + 3] = 255;
  }
  context.putImageData(image, 0, 0);
}

const percent = (value: number) => `${value > 0 ? '+' : ''}${(100 * value).toFixed(1)}%`;

const ROWS: { label: string; value: (s: ModelStatus) => string }[] = [
  { label: '与 DNS 的相关系数', value: (s) => s.correlation.toFixed(3) },
  { label: '相对误差', value: (s) => `${(100 * s.error).toFixed(1)}%` },
  { label: '能量偏差', value: (s) => percent(s.energyBias) },
  { label: '拟能偏差', value: (s) => percent(s.enstrophyBias) },
  { label: '每时间单位耗时', value: (s) => (s.cost > 0 ? `${s.cost.toFixed(0)} ms` : '—') },
];

export default function TurbulenceLab({ links = [] }: { links?: { href: string; label: string }[] }) {
  const [flow, setFlow] = useState<FlowId>('decay');
  const [baseline, setBaseline] = useState<BaselineId>('jansen-held');
  const [seed, setSeed] = useState(1);
  const [paused, setPaused] = useState(false);
  const [phase, setPhase] = useState<Phase>({ kind: 'prepare', progress: 0 });
  const [status, setStatus] = useState<Status | null>(null);
  const [history, setHistory] = useState<Sample[]>([]);
  const worker = useRef<Worker | null>(null);
  const reference = useRef<HTMLCanvasElement>(null);
  const conventional = useRef<HTMLCanvasElement>(null);
  const proposed = useRef<HTMLCanvasElement>(null);

  useEffect(() => {
    const instance = new Worker(new URL('./lab.worker.ts', import.meta.url), { type: 'module' });
    worker.current = instance;
    instance.onmessage = ({ data }: MessageEvent<FromWorker>) => {
      if (data.type === 'prepare') {
        setPhase({ kind: 'prepare', progress: data.progress });
      } else if (data.type === 'frame') {
        paint(reference.current, data.fields[0], data.scale);
        paint(conventional.current, data.fields[1], data.scale);
        paint(proposed.current, data.fields[2], data.scale);
        setPhase({ kind: 'running' });
        setStatus({ time: data.time, span: data.span, baseline: data.baseline, nrc: data.nrc, speed: data.speed });
        setHistory((h) => [...h, { time: data.time, baseline: data.baseline.correlation, nrc: data.nrc.correlation }]);
      } else if (data.type === 'done') {
        setPhase({ kind: 'done' });
      } else {
        setPhase({ kind: 'error', message: data.message });
      }
    };
    instance.onerror = () => setPhase({ kind: 'error', message: '浏览器未能启动计算线程，请刷新页面后重试。' });
    instance.postMessage({ type: 'start', flow, baseline, seed });
    return () => instance.terminate();
  }, [flow, baseline, seed]);

  const reset = () => {
    setPaused(false);
    setPhase({ kind: 'prepare', progress: 0 });
    setStatus(null);
    setHistory([]);
  };
  const togglePause = () => {
    worker.current?.postMessage({ type: 'pause', paused: !paused });
    setPaused(!paused);
  };

  const baselineLabel = BASELINES.find((b) => b.id === baseline)!.label;
  const active = phase.kind === 'prepare' || phase.kind === 'running';
  const panels = [
    { ref: reference, title: 'DNS 参考', detail: `${DNS_GRID}² 网格`, tone: 'text-slate-100' },
    { ref: conventional, title: baselineLabel, detail: `${LES_GRID}² 网格，K = ${BASELINE_CUTOFF}`, tone: 'text-amber-300' },
    { ref: proposed, title: '无反射级串闭合', detail: `${LES_GRID}² 网格，K = ${NRC_CUTOFF}`, tone: 'text-sky-300' },
  ];

  return (
    <main className={`${styles.lab} min-h-dvh bg-[var(--lab-bg)] text-[var(--lab-text)]`}>
      <header className="border-b border-[var(--lab-border)] bg-[var(--lab-panel)]">
        <div className="mx-auto flex max-w-[1240px] flex-wrap items-center justify-between gap-x-6 gap-y-1 px-[16px] py-[10px] sm:px-[28px]">
          <h1 className="text-[17px] font-semibold text-slate-50">湍流闭合实验室</h1>
          <nav className="flex gap-5 text-[14px]">
            {links.map(({ href, label }) => (
              <Link key={href} href={href} target={href.startsWith('/') ? undefined : '_blank'} className="py-2 text-sky-300 hover:underline">{label}</Link>
            ))}
          </nav>
        </div>
      </header>

      <div className="mx-auto max-w-[1240px] px-[16px] pb-[88px] pt-[28px] sm:px-[28px]">
        <section aria-label="实时对照">
          <div className="flex flex-wrap items-end gap-x-5 gap-y-3">
            <label className="grid gap-1.5 text-[13px] text-slate-400">
              流动
              <select
                value={flow}
                onChange={(e) => { reset(); setFlow(e.target.value as FlowId); }}
                className="min-h-[40px] rounded border border-[var(--lab-border-strong)] bg-[var(--lab-panel)] px-3 text-[14px] text-slate-100"
              >
                {Object.values(FLOWS).map((f) => <option key={f.id} value={f.id}>{f.label}</option>)}
              </select>
            </label>
            <label className="grid gap-1.5 text-[13px] text-slate-400">
              对照闭合
              <select
                value={baseline}
                onChange={(e) => { reset(); setBaseline(e.target.value as BaselineId); }}
                className="min-h-[40px] rounded border border-[var(--lab-border-strong)] bg-[var(--lab-panel)] px-3 text-[14px] text-slate-100"
              >
                {BASELINES.map((b) => <option key={b.id} value={b.id}>{b.label}</option>)}
              </select>
            </label>
            <div className="flex gap-2">
              <button
                type="button"
                onClick={togglePause}
                disabled={!active}
                className="inline-flex min-h-[40px] items-center gap-2 whitespace-nowrap rounded border border-[var(--lab-border-strong)] px-4 text-[14px] text-slate-100 hover:bg-[var(--lab-hover)] disabled:opacity-40"
              >
                {paused ? <Play size={15} aria-hidden /> : <Pause size={15} aria-hidden />}
                {paused ? '继续' : '暂停'}
              </button>
              <button
                type="button"
                onClick={() => { reset(); setSeed((s) => s + 1); }}
                className="inline-flex min-h-[40px] items-center gap-2 whitespace-nowrap rounded bg-sky-700 px-4 text-[14px] font-medium text-white hover:bg-sky-600"
              >
                <RotateCcw size={15} aria-hidden />
                换一个初始场
              </button>
            </div>
            <p role="status" aria-live={active ? 'off' : 'polite'} className="flex min-h-[40px] items-center text-[14px] tabular-nums text-slate-300">
              {phase.kind === 'prepare' && `正在生成初始湍流 ${Math.round(100 * phase.progress)}%`}
              {phase.kind === 'running' && status && `t = ${status.time.toFixed(2)} / ${status.span}`}
              {phase.kind === 'done' && status && `已完成，t = ${status.span}`}
              {phase.kind === 'error' && <span className="text-red-300">{phase.message}</span>}
            </p>
          </div>

          <div className="mt-[20px] grid grid-cols-3 gap-[8px] sm:gap-[16px]">
            {panels.map(({ ref, title, detail, tone }) => (
              <figure key={title} className="min-w-0">
                <canvas
                  ref={ref}
                  width={DISPLAY_SIZE}
                  height={DISPLAY_SIZE}
                  role="img"
                  aria-label={`${title}的涡度场`}
                  className={`aspect-square w-full bg-[#0a101e] ${status ? '' : 'opacity-0'}`}
                />
                <figcaption className="mt-2">
                  <span className={`block text-[13px] font-medium ${tone}`}>{title}</span>
                  <span className="block text-[13px] tabular-nums text-slate-400">{detail}</span>
                </figcaption>
              </figure>
            ))}
          </div>

          <div className="mt-[36px] grid gap-[40px] lg:grid-cols-[minmax(0,3fr)_minmax(0,2fr)]">
            <CorrelationChart samples={history} span={status?.span ?? 6} baselineLabel={baselineLabel} />
            <div className="overflow-x-auto">
              <table className="w-full text-[14px]">
                <thead>
                  <tr className="border-b border-[var(--lab-border-strong)] text-left">
                    <th scope="col" className="py-[11px] pr-3 font-normal text-slate-400">当前时刻</th>
                    <th scope="col" className="px-2 py-[11px] text-right font-normal text-amber-300">对照</th>
                    <th scope="col" className="py-[11px] pl-2 text-right font-normal text-sky-300">NRC</th>
                  </tr>
                </thead>
                <tbody>
                  {ROWS.map((row) => (
                    <tr key={row.label} className="border-b border-[var(--lab-border)]">
                      <th scope="row" className="py-[11px] pr-3 text-left font-normal text-slate-300">{row.label}</th>
                      <td className="px-2 py-[11px] text-right tabular-nums text-slate-100">{status ? row.value(status.baseline) : '—'}</td>
                      <td className="py-[11px] pl-2 text-right tabular-nums text-slate-100">{status ? row.value(status.nrc) : '—'}</td>
                    </tr>
                  ))}
                  <tr>
                    <th scope="row" className="py-[11px] pr-3 text-left font-normal text-slate-300">实测级串速度 s</th>
                    <td className="px-2 py-[11px] text-right text-slate-500">—</td>
                    <td className="py-[11px] pl-2 text-right tabular-nums text-slate-100">{status ? status.speed.toFixed(2) : '—'}</td>
                  </tr>
                </tbody>
              </table>
            </div>
          </div>
          <p className="mt-5 text-[13px] leading-[1.7] text-slate-400">
            实时计算的 DNS 为 {DNS_GRID}²，黏性是下方检验集的 {Math.round(VISCOSITY / report.dns.viscosity)} 倍，两处数值不能直接比较。
          </p>
        </section>

        <div className="mt-[72px]">
          <Benchmark />
        </div>

        <section aria-labelledby="method-title" className="mt-[72px] grid gap-x-[64px] gap-y-[40px] lg:grid-cols-2">
          <div>
            <h2 id="method-title" className="text-[21px] font-semibold text-slate-50">方法</h2>
            <div className="mt-3 max-w-[64ch] space-y-[14px] text-[15px] leading-[1.8] text-slate-300">
              <p>拟能沿 ln k 以速度 s 向小尺度输送。网格在波数 K 处截断后，它无路可走，会反射回来污染可分辨的大涡。</p>
              <p>NRC 把截断当作开放边界：先从可分辨场实测 s，再设一层吸收带，按设计只让约 1.8% 的拟能到达截断。</p>
              <p className="border-y border-[var(--lab-border)] py-3 text-center font-serif text-[17px] text-slate-100">
                r(k) = p s ln(1/R) · (k/K)<sup>2p</sup> − ν<sub>b</sub> k²
              </p>
              <p>第二项把吸收带取走的能量还给可分辨尺度。由此可以证明，时间连续时闭合项不改变能量，也不产生拟能。</p>
            </div>
          </div>
          <div>
            <h2 className="text-[21px] font-semibold text-slate-50">适用范围</h2>
            <ul className="mt-3 max-w-[64ch] list-disc space-y-[10px] pl-[20px] text-[15px] leading-[1.8] text-slate-300">
              <li>只在二维周期流动中检验过。三维湍流有推广公式，尚未验证。</li>
              <li>强迫尺度贴近截断时测不到级串，只换闭合不优于 Jansen–Held。</li>
              <li>丢失小尺度信息后，可预报性存在固有上限，任何闭合都无法越过。</li>
              <li>本页不接入实况资料，不能用于晴空湍流或颠簸预报。</li>
            </ul>
          </div>
        </section>
      </div>
    </main>
  );
}
