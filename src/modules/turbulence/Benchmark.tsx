'use client';

import { useState } from 'react';
import { FLOWS, type FlowId } from '@/lib/turbulence/experiments';
import report from './benchmark.json';

type Row = (typeof report.flows)[number]['grids'][number]['rows'][number];
type Metric = 'error' | 't90' | 'energyBias' | 'enstrophyBias' | 'seconds';

const METRICS: { id: Metric; label: string; note: string }[] = [
  { id: 'error', label: '预报误差', note: '固定时刻的涡度相对均方根误差，越低越好。衰减与大尺度强迫取 t\u00a0=\u00a02，β 平面取 t\u00a0=\u00a01，小尺度强迫取 t\u00a0=\u00a00.5。' },
  { id: 't90', label: '有效时效', note: '涡度场与 DNS 的相关系数降到 0.9 之前的时间，越长越好。' },
  { id: 'energyBias', label: '能量偏差', note: '预报结束时可分辨能量相对 DNS 的偏差，越接近 0 越好。' },
  { id: 'enstrophyBias', label: '拟能偏差', note: '预报结束时可分辨拟能相对 DNS 的偏差，越接近 0 越好。' },
  { id: 'seconds', label: '计算耗时', note: '单核推进一个时间单位的秒数，含闭合本身的开销。' },
];

const METHODS: { id: string; label: string; detail: string; group: 'baseline' | 'new' | 'ablation' }[] = [
  { id: 'none', label: '不加闭合', detail: 'K = n/3', group: 'baseline' },
  { id: 'dynamic-smagorinsky', label: '动态 Smagorinsky', detail: 'K = n/3', group: 'baseline' },
  { id: 'dual-balance', label: 'AFSC 双平衡', detail: 'K = n/3，仅适用于强迫流动', group: 'baseline' },
  { id: 'leith', label: 'Leith', detail: 'K = n/3，系数取自 DNS', group: 'baseline' },
  { id: 'jansen-held', label: 'Jansen–Held', detail: 'K = n/3，系数取自 DNS', group: 'baseline' },
  { id: 'hyperviscosity-tuned', label: '超黏性，逐例调参', detail: 'K = n/3，直接在检验集上选最优', group: 'baseline' },
  { id: 'nrc', label: 'NRC，仅换闭合', detail: 'K = n/3，参数固定', group: 'new' },
  { id: 'nrc-wide', label: 'NRC，完整方法', detail: 'K = n/2 − 1，参数固定', group: 'new' },
  { id: 'jansen-held-wide', label: 'Jansen–Held，扩带', detail: 'K = n/2 − 1，消融对照', group: 'ablation' },
  { id: 'hyperviscosity-tuned-wide', label: '超黏性，逐例调参并扩带', detail: 'K = n/2 − 1，消融对照', group: 'ablation' },
  { id: 'nrc-wide-same-start', label: 'NRC 完整方法，初值同基线', detail: '初值只含 k ≤ n/3，消融对照', group: 'ablation' },
];

function display(row: Row | undefined, metric: Metric) {
  const value = row?.[metric];
  if (value === undefined || value === null) return '—';
  if (metric === 'error') return `${(100 * value).toFixed(1)}%`;
  if (metric === 'energyBias' || metric === 'enstrophyBias') return `${value > 0 ? '+' : ''}${(100 * value).toFixed(1)}%`;
  return value.toFixed(2);
}

/** Lets narrow columns break the name between its two words only. */
const breakable = (label: string) => label.replace(/(衰减|强迫|急流)$/, '\u200b$1');

function badness(row: Row | undefined, metric: Metric) {
  const value = row?.[metric];
  if (value === undefined || value === null) return Infinity;
  return metric === 't90' ? -value : Math.abs(value);
}

export default function Benchmark() {
  const [grid, setGrid] = useState(128);
  const [metric, setMetric] = useState<Metric>('error');
  const flows = report.flows.map((flow) => ({ flow, table: flow.grids.find((g) => g.n === grid)! }));
  const best = flows.map(({ table }) => Math.min(...METHODS.map((m) => badness(table.rows.find((r) => r.id === m.id), metric))));
  const chosen = METRICS.find((m) => m.id === metric)!;

  return (
    <section aria-labelledby="benchmark-title">
      <div className="flex flex-wrap items-end justify-between gap-x-8 gap-y-4">
        <div className="max-w-[78ch]">
          <h2 id="benchmark-title" className="text-[21px] font-semibold text-slate-50">检验集结果</h2>
          <p className="mt-2 text-[14px] leading-[1.7] text-slate-300">
            真值是 512² 直接数值模拟，每例对应一个初始场。NRC 的参数在另一组样本上确定后冻结，β 平面急流没有参与设计。
          </p>
        </div>
        <div role="group" aria-label="网格" className="flex rounded border border-[var(--lab-border-strong)] p-0.5">
          {[64, 128].map((n) => (
            <button
              key={n}
              type="button"
              aria-pressed={grid === n}
              onClick={() => setGrid(n)}
              className="min-h-[36px] rounded-sm px-4 text-[14px] tabular-nums text-slate-300 aria-pressed:bg-[var(--lab-border)] aria-pressed:text-slate-50"
            >
              {n}² 网格
            </button>
          ))}
        </div>
      </div>

      <div role="group" aria-label="指标" className="mt-6 flex flex-wrap gap-x-[14px] sm:gap-x-[26px] border-b border-[var(--lab-border)]">
        {METRICS.map((m) => (
          <button
            key={m.id}
            type="button"
            aria-pressed={metric === m.id}
            onClick={() => setMetric(m.id)}
            className="-mb-px min-h-[44px] border-b-2 border-transparent text-[14px] text-slate-400 hover:text-slate-100 aria-pressed:border-sky-400 aria-pressed:text-slate-50"
          >
            {m.label}
          </button>
        ))}
      </div>
      <p className="mt-4 max-w-[75ch] text-[14px] leading-[1.7] text-slate-400">{chosen.note}</p>

      <div className="mt-4">
        <table className="w-full table-fixed text-[14px]">
          <colgroup>
            <col className="w-[36%] sm:w-[40%]" />
          </colgroup>
          <thead>
            <tr className="border-b border-[var(--lab-border-strong)] text-slate-400">
              <th scope="col" className="py-[11px] pr-2 text-left align-bottom font-normal sm:pl-2">方法</th>
              {flows.map(({ flow, table }) => (
                <th key={flow.id} scope="col" className="py-[11px] pl-1 align-bottom text-right font-normal sm:px-3">
                  <span className="block break-keep text-slate-200">{breakable(FLOWS[flow.id as FlowId].label)}</span>
                  <span className="block text-[13px] tabular-nums">{table.rows[0].samples} 例</span>
                </th>
              ))}
            </tr>
          </thead>
          <tbody>
            {METHODS.map((method, i) => (
              <tr
                key={method.id}
                className={`border-[var(--lab-border)] ${i > 0 && METHODS[i - 1].group !== method.group ? 'border-t-2' : 'border-t'} ${method.group === 'new' ? 'bg-[var(--lab-panel)]' : ''}`}
              >
                <th scope="row" className="py-[11px] pr-2 text-left font-normal sm:pl-2 sm:pr-4">
                  <span className={method.group === 'new' ? 'text-sky-300' : 'text-slate-200'}>{method.label}</span>
                  <span className="mt-0.5 block text-[13px] text-slate-400">{method.detail}</span>
                </th>
                {flows.map(({ flow, table }, column) => {
                  const row = table.rows.find((r) => r.id === method.id);
                  const top = badness(row, metric) === best[column];
                  return (
                    <td key={flow.id} className={`py-[11px] pl-1 text-right tabular-nums sm:px-3 ${top ? 'font-semibold text-slate-50 underline decoration-sky-400 decoration-2 underline-offset-4' : 'text-slate-300'}`}>
                      {display(row, metric)}
                    </td>
                  );
                })}
              </tr>
            ))}
          </tbody>
        </table>
      </div>
      <p className="mt-3 max-w-[78ch] text-[13px] leading-[1.7] text-slate-400">
        下划线为该列最优。完整方法的改进大部分来自扩带积分这项已有技术，新闭合单独的贡献见“仅换闭合”一行。
      </p>
    </section>
  );
}
