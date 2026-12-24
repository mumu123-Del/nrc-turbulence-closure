import type { FlowConfig } from './solver';
import { energySpectrum, type ModeTable } from './spectral';

export type FlowId = 'decay' | 'forced' | 'small' | 'beta';

export interface FlowCase {
  id: FlowId;
  label: string;
  description: string;
  flow: FlowConfig;
  /** Initial random field: peak wavenumber and energy. */
  peak: number;
  energy: number;
  /** Hyperviscous spin-up, then full-resolution adjustment, before the clock starts. */
  spinUp: number;
  settle: number;
  /** Forecast length, start times within the DNS record and the lead for error scores. */
  span: number;
  starts: number[];
  lead: number;
}

export const FLOWS: Record<FlowId, FlowCase> = {
  decay: {
    id: 'decay',
    label: '自由衰减',
    description: '无强迫，涡旋并合',
    flow: { viscosity: 1e-4, drag: 0, beta: 0, forcing: null },
    peak: 6,
    energy: 0.5,
    spinUp: 0,
    settle: 4,
    span: 5,
    starts: [0, 2.5, 5],
    lead: 2,
  },
  forced: {
    id: 'forced',
    label: '大尺度强迫',
    description: '强迫波数 4，线性摩擦',
    flow: { viscosity: 1e-4, drag: 0.1, beta: 0, forcing: { wavenumber: 4, amplitude: 1 } },
    peak: 4,
    energy: 1,
    spinUp: 40,
    settle: 4,
    span: 5,
    starts: [0, 2.5, 5],
    lead: 2,
  },
  small: {
    id: 'small',
    label: '小尺度强迫',
    description: '强迫波数 20，双向级串',
    flow: { viscosity: 1e-4, drag: 0.1, beta: 0, forcing: { wavenumber: 20, amplitude: 1 } },
    peak: 8,
    energy: 0.5,
    spinUp: 40,
    settle: 4,
    span: 1.75,
    starts: [0, 1.5, 3, 4.5, 6, 7.5],
    lead: 0.5,
  },
  beta: {
    id: 'beta',
    label: 'β 平面急流',
    description: '强迫波数 4，β = 20',
    flow: { viscosity: 1e-4, drag: 0.1, beta: 20, forcing: { wavenumber: 4, amplitude: 1 } },
    peak: 4,
    energy: 1,
    spinUp: 40,
    settle: 4,
    span: 5,
    starts: [0, 2.5, 5],
    lead: 1,
  },
};

/**
 * Amplitude A of E(k) = Aη^{2/3}k⁻³ over the given shells of a resolved field.
 * The published closures need this number from a DNS; NRC does not.
 */
export function spectralAmplitude(w: Float64Array, table: ModeTable, viscosity: number, from: number, to: number) {
  let dissipation = 0;
  for (let m = 0; m < table.count; m++) {
    dissipation += 2 * viscosity * table.k2[m] * (w[2 * m] ** 2 + w[2 * m + 1] ** 2);
  }
  const spectrum = energySpectrum(w, table);
  let sum = 0;
  for (let k = from; k <= to; k++) sum += (spectrum[k] * k ** 3) / dissipation ** (2 / 3);
  return sum / (to - from + 1);
}

/** Pattern correlation and relative error over the first `count` modes. */
export function compare(a: Float64Array, b: Float64Array, count: number) {
  let ab = 0;
  let aa = 0;
  let bb = 0;
  for (let i = 0; i < 2 * count; i++) {
    ab += a[i] * b[i];
    aa += a[i] * a[i];
    bb += b[i] * b[i];
  }
  return {
    correlation: ab / Math.sqrt(aa * bb),
    error: Math.sqrt(Math.max(0, aa + bb - 2 * ab) / bb),
  };
}

/** First time the correlation series (starting at t = 0 with value 1) falls below the threshold. */
export function horizon(series: ArrayLike<number>, interval: number, threshold: number) {
  for (let i = 1; i < series.length; i++) {
    if (!(series[i] >= threshold)) {
      const from = series[i - 1];
      const fraction = Number.isFinite(series[i]) ? (from - threshold) / (from - series[i]) : 0;
      return (i - 1 + fraction) * interval;
    }
  }
  return (series.length - 1) * interval;
}
