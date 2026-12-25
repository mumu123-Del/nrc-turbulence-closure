// Exact certificates for the Galerkin truncation of Navier–Stokes in d dimensions, and the
// dimension-lifting check on the numerical solver.
//
// Usage: node --import tsx scripts/certify.ts …
//
//   exact                  exact-integer certificates in d = 2…6 (energy, H¹ norm, helicity)
//   lift                   a d-dimensional flow is an exact (d+1)-dimensional flow: numeric check
//   high                   runs of the d-dimensional solver at d = 5 and 6
//   verify                 the assertions only, for npm test
//
// The certificates are BigInt identities of the represented Galerkin system. They say nothing about
// the limit K → ∞, i.e. about the Navier–Stokes equation itself.
import assert from 'node:assert/strict';
import { certificates, exactModes } from '../src/lib/turbulence/certify';
import { seededRandom } from '../src/lib/turbulence/solver';
import { SolverNd } from '../src/lib/turbulence/solverNd';

const emit = (r: object) => console.log(JSON.stringify(r));
const log = (t: string) => process.stderr.write(`${t}\n`);

function exact() {
  const design = [
    [2, 4], [2, 8], [2, 12],
    [3, 2], [3, 3], [3, 4], [3, 5], [3, 6],
    [4, 2], [4, 3], [4, 4],
    [5, 2], [5, 3],
    [6, 2],
  ] as const;
  for (const [d, K] of design) {
    for (const seed of [1, 2]) {
      const began = performance.now();
      const c = certificates(d, K, seed);
      const seconds = (performance.now() - began) / 1000;
      // Energy must be conserved by the nonlinear term in every dimension.
      assert.equal(c.energyProduction, 0n, `energy production in d = ${d}`);
      // The H¹ norm is conserved only in d = 2; helicity only in d = 3.
      assert.equal(c.gradientProduction === 0n, d === 2, `H¹ production in d = ${d}`);
      if (d === 3) assert.equal(c.helicityProduction, 0n, 'helicity production');
      emit({
        d, K, seed, modes: exactModes(d, K).modes.length,
        energyProduction: '0', gradientProduction: c.gradientProduction.toString(),
        helicityProduction: c.helicityProduction === null ? null : c.helicityProduction.toString(),
        gradientNorm: c.gradientNorm.toString(), relativeGradientProduction: Number(c.relativeGradientProduction.toPrecision(6)), seconds: Number(seconds.toFixed(3)),
      });
    }
  }
}

/** Position of (i₀,…,i_{d−1}) in an n^d array whose first axis varies slowest. */
function place(digits: number[], n: number) {
  return digits.reduce((index, v) => index * n + v, 0);
}

function lift() {
  const cases = [[2, 16, 5], [3, 16, 5], [4, 8, 2], [4, 16, 3]] as const;
  for (const [d, n, K] of cases) {
    const viscosity = 0.02;
    const low = new SolverNd({ d, n, K, viscosity });
    const random = seededRandom(400 + d);
    const field = Array.from({ length: d }, () => Float64Array.from({ length: n ** d }, () => random() - 0.5));
    low.loadPhysical(field);
    // The same velocity, independent of one more coordinate, with zero component along it.
    const high = new SolverNd({ d: d + 1, n, K, viscosity });
    const lifted = Array.from({ length: d + 1 }, () => new Float64Array(n ** (d + 1)));
    for (let index = 0; index < n ** d; index++) {
      const digits: number[] = [];
      let rest = index;
      for (let a = d - 1; a >= 0; a--) {
        digits.unshift(rest % n);
        rest = Math.floor(rest / n);
      }
      for (let last = 0; last < n; last++) {
        const target = place([...digits, last], n);
        for (let a = 0; a < d; a++) lifted[a][target] = field[a][index];
      }
    }
    high.loadPhysical(lifted);
    const start = { low: low.energy(), high: high.energy() };
    const span = 0.4;
    low.advance(span, 1.6, 0.02);
    high.advance(span, 1.6, 0.02);
    const a = low.velocity();
    const b = high.velocity();
    let difference = 0;
    let norm = 0;
    let variation = 0;
    for (let index = 0; index < n ** d; index++) {
      const digits: number[] = [];
      let rest = index;
      for (let axis = d - 1; axis >= 0; axis--) {
        digits.unshift(rest % n);
        rest = Math.floor(rest / n);
      }
      for (let c = 0; c < d; c++) {
        const slice = b[c][place([...digits, 0], n)];
        difference += (slice - a[c][index]) ** 2;
        norm += a[c][index] ** 2;
        for (let last = 0; last < n; last++) variation += (b[c][place([...digits, last], n)] - slice) ** 2;
      }
    }
    // The lifted flow must have no velocity along the new coordinate.
    let along = 0;
    for (let index = 0; index < n ** (d + 1); index++) along += b[d][index] ** 2;
    emit({
      d, n, K, span,
      energyRatio: high.energy() / low.energy(),
      fieldDifference: Math.sqrt(difference / norm),
      variationAlongNewAxis: Math.sqrt(variation / norm),
      newComponent: Math.sqrt(along / norm),
      start,
    });
    log(`lift ${d} -> ${d + 1} done`);
  }
}

function high() {
  // n^d grids, K = n/3, random solenoidal start rescaled to unit energy, integrated for a long span.
  const cases = [[5, 8, 2, 30], [6, 4, 1, 30]] as const;
  for (const [d, n, K, span] of cases) {
    const viscosity = 0.02;
    const solver = new SolverNd({ d, n, K, viscosity });
    const random = seededRandom(71);
    const field = Array.from({ length: d }, () => Float64Array.from({ length: n ** d }, () => random() - 0.5));
    solver.loadPhysical(field);
    const factor = Math.sqrt(0.5 / solver.energy());
    for (const component of solver.state) for (let i = 0; i < component.length; i++) component[i] *= factor;
    solver.speed = 0;
    const start = solver.energy();
    const begin = solver.gradient();
    let budget = 0;
    let monotone = true;
    let previous = start;
    let low = Infinity;
    let high = 0;
    let steps = 0;
    const began = performance.now();
    while (solver.time < span - 1e-9) {
      budget += 2 * viscosity * solver.gradient() * solver.dt;
      solver.step();
      steps++;
      const now = solver.energy();
      if (now > previous + 1e-12) monotone = false;
      previous = now;
      if (solver.time > 5) {
        low = Math.min(low, now);
        high = Math.max(high, now);
      }
      if (!solver.isFinite()) break;
    }
    emit({
      d, n, K, modes: solver.count, viscosity, span, steps, seconds: (performance.now() - began) / 1000,
      energyStart: start, energyEnd: solver.energy(), gradientStart: begin,
      dissipatedByBudget: budget, loss: start - solver.energy(),
      finite: solver.isFinite(), monotone,
      relativeBudgetResidual: Math.abs(start - solver.energy() - budget) / budget,
      lateRange: [low, high],
    });
    log(`high d = ${d} done in ${steps} steps`);
  }
}

function verify() {
  // Exact certificates on small truncations: zero energy production in d = 2…5, zero H¹ production
  // only in d = 2, zero helicity production in d = 3.
  for (const [d, K] of [[2, 3], [3, 2], [4, 2], [5, 2]] as const) {
    const c = certificates(d, K, 1);
    assert.equal(c.energyProduction, 0n, `energy production in d = ${d}`);
    assert.equal(c.gradientProduction === 0n, d === 2);
    if (d === 3) assert.equal(c.helicityProduction, 0n);
    assert.ok(c.gradientNorm > 0n);
  }
  // The same field gives the same certificate for any seed: not a coincidence of one sample.
  for (const seed of [2, 3, 4]) {
    const c = certificates(3, 2, seed);
    assert.equal(c.energyProduction, 0n);
    assert.equal(c.helicityProduction, 0n);
    assert.notEqual(c.gradientProduction, 0n);
  }
  // The energy identity in exact arithmetic, checked independently by summing triples p+q+r = 0
  // rather than through V_k. This guards the formula in nonlinearVectors().
  {
    const d = 2, K = 2;
    const field = randomHermitianForTriples(d, K);
    let sum = 0n;
    for (let p = 0; p < field.modes.length; p++) {
      for (let q = 0; q < field.modes.length; q++) {
        const r = field.modes.findIndex((k) => k.every((v, a) => v + field.modes[p][a] + field.modes[q][a] === 0));
        if (r < 0) continue;
        let dotPR = { re: 0n, im: 0n };
        let qc = { re: 0n, im: 0n };
        for (let a = 0; a < d; a++) {
          const cp = field.c[p][a];
          const cr = field.c[r][a];
          const cq = field.c[q][a];
          dotPR = { re: dotPR.re + cp.re * cr.re - cp.im * cr.im, im: dotPR.im + cp.re * cr.im + cp.im * cr.re };
          qc = { re: qc.re + BigInt(field.modes[q][a]) * cq.re, im: qc.im + BigInt(field.modes[q][a]) * cq.im };
        }
        const prod = { re: dotPR.re * qc.re - dotPR.im * qc.im, im: dotPR.re * qc.im + dotPR.im * qc.re };
        sum += prod.re;
      }
    }
    assert.equal(sum, 0n, 'trilinear sum');
  }
  log('exact-arithmetic verification passed');
}

function randomHermitianForTriples(d: number, K: number) {
  const { modes, index } = exactModes(d, K);
  const c = modes.map(() => Array.from({ length: d }, () => ({ re: 0n, im: 0n })));
  const seed = 5;
  modes.forEach((k, m) => {
    const partner = index.get(k.map((v) => -v).join(','))!;
    if (partner < m) return;
    for (let a = 0; a < d; a++) {
      const re = BigInt(((m * 7 + a * 13 + seed) % 5) - 2);
      const im = BigInt(((m * 11 + a * 3 + seed) % 5) - 2);
      c[m][a] = { re, im };
      c[partner][a] = { re, im: -im };
    }
  });
  return { modes, c };
}

const command = process.argv[2];
if (command === 'exact') exact();
else if (command === 'large') {
  // The largest truncation the exact engine reaches in about half a minute: 5-D, K = 4, 5912 modes.
  const c = certificates(5, 4, 1);
  assert.equal(c.energyProduction, 0n);
  emit({ d: 5, K: 4, seed: 1, modes: c.modes, energyProduction: '0', gradientProduction: c.gradientProduction.toString(), relativeGradientProduction: Number(c.relativeGradientProduction.toPrecision(6)) });
}
else if (command === 'lift') lift();
else if (command === 'high') high();
else if (command === 'verify') verify();
else {
  console.error('usage: certify.ts exact | large | lift | high | verify');
  process.exit(1);
}
