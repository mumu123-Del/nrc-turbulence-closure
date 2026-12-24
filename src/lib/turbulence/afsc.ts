import { NRC_DESIGN } from './closures';
import type { Closure } from './solver';
import { modeTable, prefixCount, type ModeTable } from './spectral';

/**
 * AFSC with both parameters of D(k) = A·k^2α set by measured spectral fluxes
 * instead of steady-state budgets, so it also works without forcing and away
 * from equilibrium.
 *
 * α: the closure removes energy and enstrophy in the ratio 1/⟨k²⟩_α. The same
 *    ratio is measured for the resolved fluxes through test cutoffs,
 *    q = Π_E·k²/Π_Z, and carried to the cutoff by scale similarity:
 *    ⟨k²⟩_α = K²/q. This is the dual balance with fluxes in place of sources.
 * A: budgets cannot fix the amplitude, because in equilibrium any A removes
 *    exactly the enstrophy that arrives. The cascade speed s does:
 *    A·K^2α = α·s·ln(1/R), the non-reflecting condition.
 */
export class FluxBalanceClosure implements Closure {
  static readonly MIN_ORDER = 1;
  static readonly MAX_ORDER = 8;
  readonly id = 'afsc-flux';
  order = FluxBalanceClosure.MAX_ORDER;
  speed = 0;
  /** Steps on which the flux ratio asked for more than MAX_ORDER. */
  readonly steps = { capped: 0, total: 0 };
  private readonly table: ModeTable;
  private readonly scaled: Float64Array;
  private readonly rate: Float64Array;
  private readonly shellEnd: number[];
  private readonly first: number;
  private readonly last: number;
  private flux = NaN;
  private energyFlux = NaN;
  private density = NaN;

  constructor(K: number) {
    this.table = modeTable(K);
    this.first = Math.max(1, Math.round(NRC_DESIGN.window[0] * K));
    this.last = Math.max(this.first + 1, Math.round(NRC_DESIGN.window[1] * K));
    this.shellEnd = Array.from({ length: this.last + 1 }, (_, k) => prefixCount(this.table, k));
    this.scaled = this.table.k2.map((k2) => k2 / (K * K));
    this.rate = new Float64Array(this.table.count);
  }

  prepare(w: Float64Array, jac: Float64Array, dt: number) {
    const { table, scaled, rate, shellEnd, first, last } = this;
    const { k2, count } = table;
    let transfer = 0;
    let energyTransfer = 0;
    let flux = 0;
    let energyFlux = 0;
    let density = 0;
    let m = 0;
    for (let k = 1; k <= last; k++) {
      let shell = 0;
      for (; m < shellEnd[k]; m++) {
        const t = 2 * (w[2 * m] * jac[2 * m] + w[2 * m + 1] * jac[2 * m + 1]);
        transfer += t;
        energyTransfer += t / k2[m];
        shell += w[2 * m] * w[2 * m] + w[2 * m + 1] * w[2 * m + 1];
      }
      if (k < first) continue;
      flux += transfer;
      energyFlux += energyTransfer * k * k;
      density += (k - 0.5) * shell;
    }
    let enstrophy = 0;
    for (m = 0; m < count; m++) enstrophy += w[2 * m] * w[2 * m] + w[2 * m + 1] * w[2 * m + 1];
    if (!(enstrophy > 0)) {
      rate.fill(0);
      return;
    }
    const rms = Math.sqrt(2 * enstrophy);
    if (Number.isNaN(this.flux)) {
      this.flux = flux;
      this.energyFlux = energyFlux;
      this.density = density;
    } else {
      const a = 1 - Math.exp((-dt * rms) / NRC_DESIGN.memory);
      this.flux += a * (flux - this.flux);
      this.energyFlux += a * (energyFlux - this.energyFlux);
      this.density += a * (density - this.density);
    }
    const measured = this.density > 0 ? this.flux / this.density : 0;
    this.speed = Math.min(Math.max(measured, NRC_DESIGN.floor * rms), NRC_DESIGN.ceiling * rms);

    // ⟨k²⟩_α / K², increasing in α and always below 1.
    const meanSquare = (order: number) => {
      let top = 0;
      let bottom = 0;
      for (let i = 0; i < count; i++) {
        const z = (w[2 * i] * w[2 * i] + w[2 * i + 1] * w[2 * i + 1]) * scaled[i] ** (order - 1);
        top += z * scaled[i];
        bottom += z;
      }
      return top / bottom;
    };
    const ratio = this.flux > 0 ? this.energyFlux / this.flux : 0;
    const target = ratio > 0 ? 1 / ratio : Infinity;
    let low = FluxBalanceClosure.MIN_ORDER;
    let high = FluxBalanceClosure.MAX_ORDER;
    this.steps.total++;
    if (meanSquare(high) <= target) {
      this.order = high;
      this.steps.capped++;
    } else if (meanSquare(low) >= target) {
      this.order = low;
    } else {
      for (let i = 0; i < 12; i++) {
        const middle = 0.5 * (low + high);
        if (meanSquare(middle) < target) low = middle;
        else high = middle;
      }
      this.order = 0.5 * (low + high);
    }
    const r0 = this.order * this.speed * NRC_DESIGN.attenuation;
    for (m = 0; m < count; m++) rate[m] = r0 * scaled[m] ** this.order;
  }

  damping() {
    return this.rate;
  }
}
