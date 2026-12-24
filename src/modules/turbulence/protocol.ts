import type { FlowId } from '@/lib/turbulence/experiments';

export const BASELINES = [
  { id: 'jansen-held', label: 'Jansen–Held 反向散射' },
  { id: 'leith', label: 'Leith 涡黏性' },
  { id: 'dynamic-smagorinsky', label: '动态 Smagorinsky' },
  { id: 'none', label: '不加闭合' },
] as const;

export type BaselineId = (typeof BASELINES)[number]['id'];

export type ToWorker =
  | { type: 'start'; flow: FlowId; baseline: BaselineId; seed: number }
  | { type: 'pause'; paused: boolean };

export interface ModelStatus {
  correlation: number;
  error: number;
  energyBias: number;
  enstrophyBias: number;
  /** Wall-clock milliseconds per unit of model time. */
  cost: number;
}

export interface FrameMessage {
  type: 'frame';
  time: number;
  span: number;
  /** Vorticity shown at full colour. */
  scale: number;
  /** DNS, baseline and NRC vorticity on the display grid. */
  fields: [Float32Array, Float32Array, Float32Array];
  baseline: ModelStatus;
  nrc: ModelStatus;
  /** Cascade speed measured by the closure. */
  speed: number;
}

export type FromWorker =
  | { type: 'prepare'; progress: number }
  | FrameMessage
  | { type: 'done' }
  | { type: 'error'; message: string };

export const DISPLAY_SIZE = 256;
/** LES transform grid, and the cutoffs of the conventional and the full-band truncation. */
export const LES_GRID = 64;
export const BASELINE_CUTOFF = 21;
export const NRC_CUTOFF = 31;
export const DNS_GRID = 256;
export const VISCOSITY = 6e-4;
