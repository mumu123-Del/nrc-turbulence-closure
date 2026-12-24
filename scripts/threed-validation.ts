// Three-dimensional validation suite: analytic solutions, manufactured solutions
// with terrain, wall benchmarks, grid convergence, identities and the closure
// controls requested for the AFSC study.
//
//   node --import tsx scripts/threed-validation.ts fft
//   node --import tsx scripts/threed-validation.ts exact <n>
//   node --import tsx scripts/threed-validation.ts mms <n> [eta]
//   node --import tsx scripts/threed-validation.ts poiseuille <n> <eta>
//   node --import tsx scripts/threed-validation.ts hill <n> <height> [eta]
//   node --import tsx scripts/threed-validation.ts tgv <n> <re> <closure> [dt]
//   node --import tsx scripts/threed-validation.ts report
import { mkdirSync, readFileSync, readdirSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import {
  Fft3, FixedFractional3D, FluxBalanced3D, Solver3D, bandLimitedMask, channelSolid, gridCoordinate, gridIndex,
  hillMask, maskSolid, taylorGreen, taylorGreen2D,
} from '../src/lib/threed/solver';

const OUT = process.env.THREED_DATA ?? 'data/threed';
const save = (name: string, value: unknown) => {
  mkdirSync(OUT, { recursive: true });
  writeFileSync(join(OUT, `${name}.json`), JSON.stringify(value));
};
const mean = (a: number[]) => a.reduce((x, y) => x + y, 0) / a.length;

/** Relative L2 distance of two physical-space fields. */
function distance(a: Float64Array, b: Float64Array) {
  let num = 0;
  let den = 0;
  for (let i = 0; i < a.length; i++) {
    num += (a[i] - b[i]) ** 2;
    den += b[i] * b[i];
  }
  return Math.sqrt(num / Math.max(den, 1e-300));
}

// --- transforms and normalisation -------------------------------------------
function fft(n: number) {
  const size = n ** 3;
  const fft = new Fft3(n);
  const re = new Float64Array(size);
  const im = new Float64Array(size);
  for (let i = 0; i < size; i++) {
    re[i] = Math.sin(i * 1.7) + Math.cos(i * i * 0.3);
    im[i] = Math.cos(i * 0.11) - Math.sin(i * i * 0.7);
  }
  const originalRe = Float64Array.from(re);
  const originalIm = Float64Array.from(im);
  fft.forward(re, im);
  fft.inverse(re, im);
  let roundTrip = 0;
  for (let i = 0; i < size; i++) roundTrip = Math.max(roundTrip, Math.abs(re[i] - originalRe[i]), Math.abs(im[i] - originalIm[i]));
  // A divergence-free, band-limited field must survive setVelocity unchanged.
  const solver = new Solver3D({ n, viscosity: 0 });
  const u = new Float64Array(size);
  const v = new Float64Array(size);
  const w = new Float64Array(size);
  for (let z = 0; z < n; z++) {
    for (let y = 0; y < n; y++) {
      for (let x = 0; x < n; x++) {
        const i = gridIndex(n, x, y, z);
        u[i] = Math.sin(gridCoordinate(x, n)) * Math.cos(gridCoordinate(y, n));
        v[i] = -Math.cos(gridCoordinate(x, n)) * Math.sin(gridCoordinate(y, n));
      }
    }
  }
  solver.setVelocity(u, v, w);
  const projection = Math.max(distance(solver.U, u), distance(solver.V, v), distance(solver.W, w));
  const gridEnergy = 0.5 * mean(Array.from(u, (_, i) => u[i] ** 2 + v[i] ** 2 + w[i] ** 2));
  const norm = 1 / size ** 2;
  let spectral = 0;
  for (let i = 0; i < size; i++) {
    spectral += 0.5 * norm * (solver.ur[i] ** 2 + solver.ui[i] ** 2 + solver.vr[i] ** 2 + solver.vi[i] ** 2 + solver.wr[i] ** 2 + solver.wi[i] ** 2);
  }
  // Vorticity against a second-order finite-difference estimate.
  solver.sync();
  let worst = 0;
  for (let z = 0; z < n; z++) {
    for (let y = 0; y < n; y++) {
      for (let x = 0; x < n; x++) {
        const i = gridIndex(n, x, y, z);
        const h = (2 * Math.PI) / n;
        const ip = gridIndex(n, (x + 1) % n, y, z);
        const im = gridIndex(n, (x - 1 + n) % n, y, z);
        const jp = gridIndex(n, x, (y + 1) % n, z);
        const jm = gridIndex(n, x, (y - 1 + n) % n, z);
        const fd = (v[ip] - v[im]) / (2 * h) - (u[jp] - u[jm]) / (2 * h);
        worst = Math.max(worst, Math.abs(fd - solver.Oz[i]) / Math.max(1e-3, Math.abs(solver.Oz[i])));
      }
    }
  }
  const result = { n, roundTrip, projection, energyMismatch: Math.abs(spectral / gridEnergy - 1), vorticityMismatch: worst, divergence: solver.divergenceResidual() };
  console.log(`fft n=${n}: round trip ${roundTrip.toExponential(1)}, band-limited field through the projector ${projection.toExponential(1)}, spectral/grid energy ${result.energyMismatch.toExponential(1)}, ω_z against FD ${result.vorticityMismatch.toExponential(1)}, ∇·u ${result.divergence.toExponential(1)}`);
  save(`fft-${n}`, result);
  return result;
}

// --- exact solutions ---------------------------------------------------------
/** Two exact solutions: a shear flow (linear) and a 2-D Taylor–Green vortex. */
function exact(n: number) {
  const nu = 0.02;
  const dt = 0.002;
  const size = n ** 3;
  const rows: Record<string, number> = {};
  // u = A sin y: no pressure gradient, no advection, decay e^{−νt}.
  {
    const solver = new Solver3D({ n, viscosity: nu });
    const field = (t: number) => {
      const u = new Float64Array(size);
      for (let z = 0; z < n; z++) for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) u[gridIndex(n, x, y, z)] = Math.exp(-nu * t) * Math.sin(gridCoordinate(y, n));
      return u;
    };
    solver.setVelocity(field(0), new Float64Array(size), new Float64Array(size));
    const target = 2;
    while (solver.time < target - 1e-12) solver.step(dt);
    solver.sync();
    rows.shear = distance(solver.U, field(target));
    rows.shearDivergence = solver.divergenceResidual();
  }
  // Two-dimensional Taylor–Green: an exact solution of the full nonlinear system.
  {
    const solver = new Solver3D({ n, viscosity: nu });
    const field = (t: number) => taylorGreen2D(n, Math.exp(-2 * nu * t));
    const [u0, v0, w0] = field(0);
    solver.setVelocity(u0, v0, w0);
    const target = 2;
    while (solver.time < target - 1e-12) solver.step(dt);
    solver.sync();
    const [ue, ve, we] = field(target);
    rows.taylorGreen = Math.max(distance(solver.U, ue), distance(solver.V, ve), distance(solver.W, we));
    rows.taylorGreenDivergence = solver.divergenceResidual();
    // Kinematic identity ⟨|∇u|²⟩ = ⟨|ω|²⟩ for periodic divergence-free fields.
    rows.kinematicIdentity = Math.abs(solver.gradientSquare() / (2 * solver.enstrophy()) - 1);
  }
  console.log(`exact n=${n}: shear ${rows.shear.toExponential(2)}, Taylor–Green ${rows.taylorGreen.toExponential(2)}, ∇·u ${rows.taylorGreenDivergence.toExponential(1)}, ⟨|∇u|²⟩/⟨|ω|²⟩ ${rows.kinematicIdentity.toExponential(1)}`);
  save(`exact-${n}`, rows);
  return rows;
}

// --- temporal order ---------------------------------------------------------
/**
 * The exact solutions above are band limited, so a spectral solver has no spatial
 * truncation error to measure on them; they do pin down the time integrator. This
 * runs the two-dimensional Taylor–Green vortex at dt and dt/2 and reports the
 * observed order.
 */
function temporalOrder(n: number) {
  const nu = 0.02;
  const target = 1;
  const run = (dt: number) => {
    const solver = new Solver3D({ n, viscosity: nu });
    const [u0, v0, w0] = taylorGreen2D(n);
    solver.setVelocity(u0, v0, w0);
    while (solver.time < target - 1e-12) solver.step(dt);
    solver.sync();
    const [ue, ve, we] = taylorGreen2D(n, Math.exp(-2 * nu * solver.time));
    return Math.max(distance(solver.U, ue), distance(solver.V, ve), distance(solver.W, we));
  };
  const coarse = run(target / 200);
  const fine = run(target / 400);
  const result = { n, coarse, fine, order: Math.log2(coarse / fine) };
  console.log(`temporal order n=${n}: dt=1/200 ${coarse.toExponential(2)}, dt=1/400 ${fine.toExponential(2)}, observed order ${result.order.toFixed(2)}`);
  save(`temporal-${n}`, result);
  return result;
}

// --- wall benchmark: plane Poiseuille flow ----------------------------------
function poiseuille(n: number, eta: number, horizon = 12) {
  const nu = 0.05;
  const force = 1;
  const y0 = Math.PI * 0.5;
  const y1 = Math.PI * 1.5;
  const half = (y1 - y0) / 2;
  const centre = (y0 + y1) / 2;
  const solid = channelSolid(n, y0, y1, eta);
  const size = n ** 3;
  const fx = new Float64Array(size).fill(force);
  const solver = new Solver3D({ n, viscosity: nu, solid, force: [fx, new Float64Array(size), new Float64Array(size)] });
  const dt = Math.min(0.25 / n, 0.4 * eta);
  // Start from the exact profile restricted to the fluid: only the penalisation
  // error has to relax, which takes a few time units instead of forty.
  const start = new Float64Array(size);
  for (let z = 0; z < n; z++) {
    for (let y = 0; y < n; y++) {
      const cy = gridCoordinate(y, n);
      const value = cy > y0 && cy < y1 ? (force / (2 * nu)) * (half * half - (cy - centre) ** 2) : 0;
      for (let x = 0; x < n; x++) start[gridIndex(n, x, y, z)] = value;
    }
  }
  solver.setVelocity(start, new Float64Array(size), new Float64Array(size));
  let previous = -1;
  while (solver.time < horizon && Math.abs(solver.energy() - previous) > 1e-10 * Math.max(1e-9, solver.energy())) {
    previous = solver.energy();
    solver.step(dt);
  }
  solver.sync();
  // Exact profile u = F/(2ν)(half² − (y−centre)²) between the walls.
  const exact = new Float64Array(size);
  let slip = 0;
  let error = 0;
  let norm = 0;
  for (let z = 0; z < n; z++) {
    for (let y = 0; y < n; y++) {
      const cy = gridCoordinate(y, n);
      const inside = cy > y0 && cy < y1;
      const value = inside ? (force / (2 * nu)) * (half * half - (cy - centre) ** 2) : 0;
      for (let x = 0; x < n; x++) {
        const i = gridIndex(n, x, y, z);
        exact[i] = value;
        if (inside) {
          error += (solver.U[i] - value) ** 2;
          norm += value * value;
        } else {
          // Solid cells that touch the fluid: their speed is the wall slip.
          for (const neighbour of [(y + 1) % n, (y - 1 + n) % n]) {
            const j = gridIndex(n, x, neighbour, z);
            const cy2 = gridCoordinate(neighbour, n);
            if (cy2 > y0 && cy2 < y1) slip = Math.max(slip, Math.abs(solver.U[j]));
          }
        }
      }
    }
  }
  const result = {
    n, eta, error: Math.sqrt(error / norm), slip, peak: Math.max(...Array.from(solver.U)),
    exactPeak: (force / (2 * nu)) * half * half, time: solver.time, divergence: solver.divergenceResidual(),
    energyBalance: Math.abs(solver.forcingWork - 2 * nu * solver.enstrophy() - solver.penalisationWork) / solver.forcingWork,
  };
  console.log(`poiseuille n=${n} η=${eta}: profile error ${(100 * result.error).toFixed(2)}%, slip ${(100 * (slip / result.exactPeak)).toFixed(2)}% of the peak, steady balance ${result.energyBalance.toExponential(1)}`);
  save(`poiseuille-${n}-${eta}-T${horizon}`, result);
  return result;
}

// --- terrain: flow over a Gaussian hill -------------------------------------
function hill(n: number, height: number, eta: number, horizon = 12) {
  const nu = 0.02;
  const force = 0.5;
  const mask = bandLimitedMask(n, Math.floor(n / 3), hillMask(n, height, 1.0));
  const solid = maskSolid(n, mask, eta);
  const size = n ** 3;
  const fx = new Float64Array(size).fill(force);
  const solver = new Solver3D({ n, viscosity: nu, solid, force: [fx, new Float64Array(size), new Float64Array(size)] });
  const dt = Math.min(0.25 / n, 0.4 * eta);
  // Start from a uniform stream; only the disturbance around the hill has to develop.
  const start = new Float64Array(size).fill(1);
  for (let i = 0; i < size; i++) if (mask[i] > 0) start[i] = 0;
  solver.setVelocity(start, new Float64Array(size), new Float64Array(size));
  let previous = -1;
  while (solver.time < horizon && Math.abs(solver.energy() - previous) > 1e-9 * Math.max(1e-9, solver.energy())) {
    previous = solver.energy();
    solver.step(dt);
  }
  solver.sync();
  // Far-field speed, perturbation over the hill, and flow inside the solid.
  let far = 0;
  let farCount = 0;
  let perturbation = 0;
  let penetration = 0;
  let solidCount = 0;
  for (let z = 0; z < n; z++) {
    for (let y = 0; y < n; y++) {
      const cy = gridCoordinate(y, n);
      const away = Math.abs(cy - Math.PI) > 2.2;
      for (let x = 0; x < n; x++) {
        const i = gridIndex(n, x, y, z);
        if (mask[i] === 1) {
          penetration = Math.max(penetration, Math.hypot(solver.U[i], solver.V[i], solver.W[i]));
          solidCount++;
        } else {
          if (away) {
            far += solver.U[i];
            farCount++;
          }
          const cx = gridCoordinate(x, n);
          if (Math.abs(cx - Math.PI) < 0.6 && Math.abs(cy - Math.PI) < 0.6) perturbation = Math.max(perturbation, Math.abs(solver.U[i]));
        }
      }
    }
  }
  const meanFar = far / Math.max(1, farCount);
  const result = {
    n, height, eta, meanFar, perturbation, ratio: perturbation / Math.max(1e-12, meanFar),
    penetration, solidFraction: solidCount / size, time: solver.time,
    divergence: solver.divergenceResidual(),
    energyBalance: Math.abs(solver.forcingWork - 2 * nu * solver.enstrophy() - solver.penalisationWork) / Math.max(1e-12, solver.forcingWork),
    spectrum: Array.from(solver.shellEnergy, (v) => Number(v.toPrecision(5))),
  };
  console.log(`hill n=${n} h=${height}: mean far-field ${meanFar.toFixed(3)}, perturbation ${perturbation.toFixed(3)} (ratio ${result.ratio.toFixed(3)}), speed inside the solid ${penetration.toExponential(1)}, steady balance ${result.energyBalance.toExponential(1)}`);
  save(`hill-${n}-${height}-eta${eta}-T${horizon}`, result);
  return result;
}

// --- Taylor–Green vortex at Re = 1600 --------------------------------------
function tgv(n: number, re: number, closureId: string, dtOverride?: number) {
  const nu = 1 / re;
  const closure = closureId === 'none' ? null
    : closureId === 'fixed' ? new FixedFractional3D(n, Math.floor(n / 3), 1e-3, 2)
    : closureId === 'fixed-half' ? new FixedFractional3D(n, Math.floor(n / 3), 0.05, 5 / 6)
    : null;
  const solver = new Solver3D({ n, viscosity: nu, closure });
  if (closureId === 'flux') solver.closure = new FluxBalanced3D(solver);
  const [u, v, w] = taylorGreen(n);
  solver.setVelocity(u, v, w);
  const dt = dtOverride ?? Math.min(0.4 / Math.max(1, solver.maxSpeed() * n / 3), 2 / (nu * (n / 3) ** 2));
  const series: { t: number; energy: number; enstrophy: number; identity: number; divergence: number; alpha: number; amplitude: number }[] = [];
  const target = 10;
  // Energy removed by the closure itself, (1/N²)Σ r|û|², so that the identity is
  // checked for closure runs as well as for the viscous ones.
  const closureDissipation = () => {
    const rate = solver.closure?.damping();
    if (!rate) return 0;
    let sum = 0;
    const comps = [solver.ur, solver.ui, solver.vr, solver.vi, solver.wr, solver.wi];
    for (let c = 0; c < 6; c++) for (let i = 0; i < rate.length; i++) sum += rate[i] * comps[c][i] ** 2;
    return sum / solver.size ** 2;
  };
  let enstrophyBefore = solver.enstrophy();
  let energyBefore = solver.energy();
  let closureBefore = closureDissipation();
  let worstIdentity = 0;
  while (solver.time < target) {
    solver.step(dt);
    const closureAfter = closureDissipation();
    const dissipationMean = nu * (enstrophyBefore + solver.enstrophy()) + 0.5 * (closureBefore + closureAfter);
    worstIdentity = Math.max(worstIdentity, Math.abs(solver.energy() - energyBefore + dt * dissipationMean) / Math.max(1e-12, dt * dissipationMean));
    energyBefore = solver.energy();
    enstrophyBefore = solver.enstrophy();
    closureBefore = closureAfter;
    if (!solver.isFinite()) {
      console.log(`tgv n=${n} ${closureId}: DIVERGED at t=${solver.time.toFixed(2)}`);
      save(`tgv-${n}-${closureId}`, { n, re, closure: closureId, diverged: solver.time });
      return;
    }
    if (series.length === 0 || solver.time - series[series.length - 1].t >= 0.1 - 1e-9) {
      series.push({
        t: Number(solver.time.toFixed(4)), energy: solver.energy(), enstrophy: solver.enstrophy(),
        identity: worstIdentity, divergence: solver.divergenceResidual(),
        alpha: solver.closure instanceof FluxBalanced3D ? solver.closure.order : closureId === 'fixed' ? 2 : closureId === 'fixed-half' ? 5 / 6 : 0,
        amplitude: solver.closure instanceof FluxBalanced3D ? solver.closure.amplitude : closureId === 'fixed' ? 1e-3 : closureId === 'fixed-half' ? 0.05 : 0,
      });
    }
  }
  solver.sync();
  const peak = series.reduce((a, b) => (b.enstrophy > a.enstrophy ? b : a));
  const result = {
    n, re, closure: closureId, dt, steps: solver.steps, seconds: 0,
    peakEnstrophyTime: peak.t, peakEnstrophy: peak.enstrophy,
    finalEnergy: series[series.length - 1].energy,
    energyAt5: series.find((s) => s.t >= 5)?.energy ?? null,
    identity: worstIdentity, divergence: series[series.length - 1].divergence,
    kinematicIdentity: Math.abs(solver.gradientSquare() / (2 * solver.enstrophy()) - 1),
    alpha: series[series.length - 1].alpha, amplitude: series[series.length - 1].amplitude,
    cutoff: solver.cutoff, resolutionRatio: solver.cutoff / Math.max(1e-9, Math.sqrt(Math.max(...series.map((s) => s.enstrophy))) / (2 * solver.energy())),
    series,
    spectrum: Array.from(solver.shellEnergy, (v) => Number(v.toPrecision(5))),
  };
  console.log(`tgv n=${n} Re=${re} ${closureId}: peak enstrophy ${result.peakEnstrophy.toFixed(3)} at t=${result.peakEnstrophyTime.toFixed(2)}, E(10)=${result.finalEnergy.toFixed(4)}, E(5)=${String(result.energyAt5?.toFixed(4))}, identity ${result.identity.toExponential(1)}, ∇·u ${result.divergence.toExponential(1)}, α=${result.alpha.toFixed(2)}`);
  save(`tgv-${n}-${closureId}`, result);
  return result;
}

const [command, ...args] = process.argv.slice(2);
if (command === 'fft') fft(Number(args[0] ?? 32));
else if (command === 'exact') exact(Number(args[0] ?? 32));
else if (command === 'order') temporalOrder(Number(args[0] ?? 16));
else if (command === 'poiseuille') poiseuille(Number(args[0] ?? 32), Number(args[1] ?? 0.05), Number(args[2] ?? 12));
else if (command === 'hill') hill(Number(args[0] ?? 32), Number(args[1] ?? 0.8), Number(args[2] ?? 0.05), Number(args[3] ?? 12));
else if (command === 'tgv') tgv(Number(args[0] ?? 32), Number(args[1] ?? 1600), args[2] ?? 'none', args[3] ? Number(args[3]) : undefined);
else if (command === 'report') {
  for (const file of readdirSync(OUT).filter((f) => f.endsWith('.json')).sort()) {
    const r = JSON.parse(readFileSync(join(OUT, file), 'utf8')) as Record<string, unknown>;
    delete r.series;
    delete r.spectrum;
    console.log(file.replace('.json', ''), JSON.stringify(r));
  }
} else {
  console.error('usage: threed-validation.ts fft|exact|order|poiseuille|hill|tgv|report …');
  process.exit(1);
}
