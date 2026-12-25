import { CascadeClosure3, type Closure3, type Solver3 } from './solver3';
import type { Modes3 } from './spectral3';

/**
 * A layer whose shape is the usual (k/K)^2p profile of CascadeClosure3, but whose total extraction
 * is normalised at every step so that its energy-weighted mean damping rate equals a prescribed
 * constant lambda. This isolates the order p from the simultaneous change of overall strength
 * r0 ∝ (p − 1/3)/2 in the unmodified closure.
 */
export class FixedExtractionOrder3 implements Closure3 {
  readonly id: string;
  private readonly inner: CascadeClosure3;
  private lastRawMean = 0;
  private lastScale = 1;

  constructor(
    modes: Modes3,
    readonly order: number,
    readonly targetLambda: number,
    design: ConstructorParameters<typeof CascadeClosure3>[1] = {},
  ) {
    this.id = `fixed-extraction:p${order}`;
    this.inner = new CascadeClosure3(modes, { ...design, order });
  }

  prepare(solver: Solver3, dt: number) {
    this.inner.prepare(solver, dt);
    const rate = this.inner.damping();
    const { state } = solver;
    let weight = 0;
    let mean = 0;
    for (let m = 0; m < rate.length; m++) {
      let energy = 0;
      for (let c = 0; c < 3; c++) energy += state[c][2 * m] ** 2 + state[c][2 * m + 1] ** 2;
      weight += energy;
      mean += rate[m] * energy;
    }
    this.lastRawMean = weight > 0 ? mean / weight : 0;
    if (this.lastRawMean > 0 && Number.isFinite(this.lastRawMean)) {
      this.lastScale = this.targetLambda / this.lastRawMean;
      for (let m = 0; m < rate.length; m++) rate[m] *= this.lastScale;
    } else {
      this.lastScale = 0;
      for (let m = 0; m < rate.length; m++) rate[m] = 0;
    }
  }

  damping() {
    return this.inner.damping();
  }

  get diagnostics() {
    return { rawMean: this.lastRawMean, scale: this.lastScale, target: this.targetLambda };
  }
}

/**
 * Normalise the shaped profile so that its largest rate (at the cutoff, where (k/K)^2p = 1) is a
 * prescribed r0 at every step. This isolates the profile exponent from the r0 ∝ (p − 1/3)/2 factor.
 */
export class ConstantCutoffOrder3 implements Closure3 {
  readonly id: string;
  private readonly inner: CascadeClosure3;
  private lastScale = 1;

  constructor(
    modes: Modes3,
    readonly order: number,
    readonly targetR0: number,
    design: ConstructorParameters<typeof CascadeClosure3>[1] = {},
  ) {
    this.id = `constant-cutoff:p${order}`;
    this.inner = new CascadeClosure3(modes, { ...design, order });
  }

  prepare(solver: Solver3, dt: number) {
    this.inner.prepare(solver, dt);
    const rate = this.inner.damping();
    let max = 0;
    for (const value of rate) if (value > max) max = value;
    if (max > 0 && Number.isFinite(max)) {
      this.lastScale = this.targetR0 / max;
      for (let m = 0; m < rate.length; m++) rate[m] *= this.lastScale;
    }
  }

  damping() {
    return this.inner.damping();
  }

  get diagnostics() {
    return { scale: this.lastScale, targetR0: this.targetR0 };
  }
}
