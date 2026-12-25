import type { Closure3, Solver3 } from './solver3';
import type { Modes3 } from './spectral3';

/**
 * An absorbing layer with three independent knobs, unlike CascadeClosure3 where one order p
 * controls both the width and (through r0 ∝ (p − 1/3)/2) the strength:
 *
 *   r(k) = rK · [ (k/K − start) / (1 − start) ]_+^p
 *
 *   rK    — rate at the cutoff (strength), held constant,
 *   start — fraction of K below which the layer is exactly zero (the layer occupies k > start·K),
 *   p     — how the rate rises inside that band (curvature).
 *
 * Width and curvature can then be varied at fixed strength, which the single-order family cannot do.
 */
export class TwoParameterLayer3 implements Closure3 {
  readonly id: string;
  private readonly rate: Float64Array;

  constructor(
    modes: Modes3,
    readonly rK: number,
    readonly start: number,
    readonly order: number,
  ) {
    if (!(start >= 0 && start < 1) || !(order > 0) || !(rK >= 0)) {
      throw new Error(`invalid layer parameters rK=${rK} start=${start} p=${order}`);
    }
    this.id = `layer2:rK${rK}:start${start}:p${order}`;
    const K = modes.K;
    this.rate = modes.k2.map((k2) => {
      const x = Math.sqrt(k2) / K;
      const t = (x - start) / (1 - start);
      return t > 0 ? rK * t ** order : 0;
    });
  }

  prepare(_solver: Solver3, _dt: number) {}

  damping() {
    return this.rate;
  }
}
