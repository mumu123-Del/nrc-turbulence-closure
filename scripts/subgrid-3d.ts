// What the unresolved scales really do to the resolved ones in three dimensions, and which
// closures reproduce it. Usage: node --import tsx scripts/subgrid-3d.ts …
//
//   truth <case>            128³ reference; writes data/3d/subgrid-<case>.bin and results/subgrid/<case>.json
//   apriori <case> <closure>…   what each closure would drain from the true resolved field, shell by shell
//   les <case> <n> <closure>…   coarse runs from the same initial state, scored against the reference
//
// Design set: `tgv` (Taylor–Green vortex, Re = 1600) and `iso-1` (decaying isotropic turbulence).
// Held out: `iso-2`, `iso-3` (other seeds), `thin-4`, `thin-5` (other seeds, half the viscosity),
// and the flow over a hill of scripts/three-d.ts.
//
// For a cutoff Kc the exact subgrid transfer is T(k|Kc) = û*·[N(u) − N(ū)] with ū the field cut at
// Kc, summed over the shell k. It is measured from the 128³ field, nothing is modelled.
import { mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { Solver3, moments3, spectrum3, vec3, type Vec3 } from '../src/lib/turbulence/solver3';
import { closure3 } from '../src/lib/turbulence/closures3';
import { OracleDrain3 } from '../src/lib/turbulence/oracle';
import { OracleExact3, OracleRate3 } from '../src/lib/turbulence/oracleStable';
import { modes3, prefix3 } from '../src/lib/turbulence/spectral3';
import { seededRandom } from '../src/lib/turbulence/solver';

const TAU = 2 * Math.PI;
const INTERVAL = 0.5;
const STORED = 21;
const CUTS = [{ K: 10, n: 32 }, { K: 14, n: 64 }, { K: 21, n: 64 }];
const CASES: Record<string, { viscosity: number; span: number; seed: number }> = {
  tgv: { viscosity: 1 / 1600, span: 10, seed: 0 },
  'iso-1': { viscosity: 0.004, span: 5, seed: 1 },
  'iso-2': { viscosity: 0.004, span: 5, seed: 2 },
  'iso-3': { viscosity: 0.004, span: 5, seed: 3 },
  'thin-4': { viscosity: 0.002, span: 5, seed: 4 },
  'thin-5': { viscosity: 0.002, span: 5, seed: 5 },
};
const file = (id: string) => `data/3d/subgrid-${id}.bin`;

function start(solver: Solver3, seed: number) {
  if (seed === 0) {
    const u = solver.physicalVelocity();
    const { n } = solver;
    const dx = TAU / n;
    for (let ix = 0; ix < n; ix++) for (let iy = 0; iy < n; iy++) for (let iz = 0; iz < n; iz++) {
      const j = (ix * n + iy) * n + iz;
      u[0][j] = Math.sin(ix * dx) * Math.cos(iy * dx) * Math.cos(iz * dx);
      u[1][j] = -Math.cos(ix * dx) * Math.sin(iy * dx) * Math.cos(iz * dx);
      u[2][j] = 0;
    }
    solver.loadPhysical(u);
    return;
  }
  // E(k) ∝ k⁴·exp(−2(k/3)²), random phases, energy ½.
  const random = seededRandom(1000 + seed);
  const { modes, state } = solver;
  const top = prefix3(modes, 10);
  for (let m = 1; m < top; m++) {
    const amplitude = Math.sqrt(modes.k2[m]) * Math.exp(-modes.k2[m] / 9);
    for (const u of state) {
      u[2 * m] = amplitude * (random() - 0.5);
      u[2 * m + 1] = amplitude * (random() - 0.5);
    }
  }
  solver.project(state);
  const scale = Math.sqrt(0.5 / moments3(state, modes).energy);
  for (const u of state) for (let i = 0; i < u.length; i++) u[i] *= scale;
  solver.speed = 0;
}

function truth(id: string) {
  const { viscosity, span, seed } = CASES[id];
  mkdirSync('data/3d', { recursive: true });
  mkdirSync('results/subgrid', { recursive: true });
  const solver = new Solver3({ n: 128, K: 42, flow: { viscosity } });
  start(solver, seed);
  const cuts = CUTS.map(({ K, n }) => new Solver3({ n, K, flow: { viscosity } }));
  const stored = prefix3(solver.modes, STORED);
  const frames = span / INTERVAL + 1;
  const record = new Float32Array(frames * 6 * stored);
  const rows: object[] = [];
  const began = performance.now();
  for (let f = 0; f < frames; f++) {
    if (f > 0) solver.advance(INTERVAL, 2, 0.04);
    solver.measure();
    solver.state.forEach((u, c) => record.set(u.subarray(0, 2 * stored), (f * 3 + c) * 2 * stored));
    const { energy, enstrophy } = moments3(solver.state, solver.modes);
    const dissipation = 2 * viscosity * enstrophy;
    rows.push({
      time: solver.time, energy, dissipation, kEta: 42 * (viscosity ** 3 / dissipation) ** 0.25,
      spectrum: Array.from(spectrum3(solver.state, solver.modes)),
      cuts: cuts.map((cut) => {
        cut.setState(solver.state);
        cut.measure();
        const transfer = new Float64Array(cut.K + 1);
        const weight = new Float64Array(cut.K + 1);
        for (let m = 1; m < cut.count; m++) {
          const shell = Math.round(Math.sqrt(cut.modes.k2[m]));
          transfer[shell] += solver.transfer[m] - cut.transfer[m];
          let p = 0;
          for (let c = 0; c < 3; c++) p += cut.state[c][2 * m] ** 2 + cut.state[c][2 * m + 1] ** 2;
          weight[shell] += 2 * cut.modes.k2[m] * p;
        }
        // Energy the resolved shells lose to the unresolved ones, and 2k²E of the shell.
        return { K: cut.K, loss: Array.from(transfer, (v) => -v), weight: Array.from(weight) };
      }),
    });
    writeFileSync(`results/subgrid/${id}.json`, JSON.stringify({ case: id, n: 128, viscosity, seed, rows }));
    process.stderr.write(`${id} t=${solver.time.toFixed(1)} E=${energy.toFixed(4)} eps=${dissipation.toExponential(2)} ${((performance.now() - began) / 60000).toFixed(1)} min\n`);
  }
  writeFileSync(file(id), new Uint8Array(record.buffer));
}

/** Applies fresh closures to the reference cut at K: no time integration, no accumulated error. */
function apriori(id: string, specs: string[]) {
  const { viscosity, span } = CASES[id];
  const raw = readFileSync(file(id));
  const record = new Float32Array(raw.buffer.slice(raw.byteOffset, raw.byteOffset + raw.length));
  const width = 2 * prefix3(modes3(STORED), STORED);
  for (const { K, n } of CUTS) {
    const modes = modes3(K);
    for (let f = 0; f <= span / INTERVAL; f++) {
      const u = [0, 1, 2].map((c) => Float64Array.from(record.subarray((f * 3 + c) * width, (f * 3 + c) * width + 2 * modes.count))) as Vec3;
      const loss: Record<string, number[]> = {};
      let resolvedFlux: number[] = [];
      for (const spec of specs) {
        const closure = closure3(spec, K, n)!;
        const solver = new Solver3({ n, K, flow: { viscosity }, closure });
        solver.setState(u);
        solver.measure();
        closure.prepare(solver, 0.01);
        const extra = vec3(2 * modes.count);
        closure.addTendency?.(solver.state, extra);
        const rate = closure.damping();
        const out = new Float64Array(K + 1);
        const gained = new Float64Array(K + 1);
        for (let m = 1; m < modes.count; m++) {
          const shell = Math.round(Math.sqrt(modes.k2[m]));
          gained[shell] += solver.transfer[m];
          for (let c = 0; c < 3; c++) for (const i of [2 * m, 2 * m + 1]) out[shell] += 2 * u[c][i] * (rate[m] * u[c][i] - extra[c][i]);
        }
        loss[spec] = Array.from(out);
        let total = 0;
        resolvedFlux = Array.from(gained, (g) => (total -= g));
      }
      console.log(JSON.stringify({ case: id, K, time: f * INTERVAL, resolvedFlux, loss }));
    }
  }
}

/** Coarse runs, scored on every frame over |k| ≤ 0.75K and on the spectrum up to K. */
function les(id: string, n: number, specs: string[]) {
  const { viscosity, span } = CASES[id];
  const K = Math.floor(n / 3);
  const raw = readFileSync(file(id));
  const record = new Float32Array(raw.buffer.slice(raw.byteOffset, raw.byteOffset + raw.length));
  const modes = modes3(K);
  const width = 2 * prefix3(modes3(STORED), STORED);
  const frame = (f: number) => [0, 1, 2].map((c) => Float64Array.from(record.subarray((f * 3 + c) * width, (f * 3 + c) * width + 2 * modes.count))) as Vec3;
  const near = prefix3(modes, 0.75 * K);
  for (const spec of specs) {
    let closure: ReturnType<typeof closure3> = spec.startsWith('oracle') ? null : closure3(spec, K, n);
    if (spec.startsWith('oracle')) {
      const truth = JSON.parse(readFileSync(`results/subgrid/${id}.json`, 'utf8')) as {
        rows: { time: number; cuts: { K: number; loss: number[]; weight: number[] }[] }[];
      };
      const times = truth.rows.map((r) => r.time);
      const cut = (r: { cuts: { K: number; loss: number[]; weight: number[] }[] }) => r.cuts.find((c) => c.K === K)!;
      const loss = truth.rows.map((r) => cut(r).loss);
      const weight = truth.rows.map((r) => cut(r).weight);
      closure = spec === 'oracle-exact' ? new OracleExact3(modes, times, loss)
        : spec === 'oracle-rate' ? new OracleRate3(modes, times, loss, weight, true)
        : spec === 'oracle-rate-raw' ? new OracleRate3(modes, times, loss, weight, false)
        : new OracleDrain3(modes, times, loss, spec === 'oracle-backscatter');
    }
    const solver = new Solver3({ n, K, flow: { viscosity }, closure });
    solver.setState(frame(0));
    const rows: object[] = [];
    const began = performance.now();
    for (let f = 1; f <= span / INTERVAL && solver.isFinite(); f++) {
      solver.advance(INTERVAL, 2, 0.04);
      const target = frame(f);
      let difference = 0;
      let norm = 0;
      for (let c = 0; c < 3; c++) for (let i = 0; i < 2 * near; i++) {
        difference += (solver.state[c][i] - target[c][i]) ** 2;
        norm += target[c][i] ** 2;
      }
      const model = spectrum3(solver.state, modes);
      const exact = spectrum3(target, modes);
      let spectral = 0;
      for (let k = 1; k <= K; k++) spectral += Math.log(model[k] / exact[k]) ** 2;
      const total = (s: Float64Array) => s.reduce((a, b) => a + b, 0);
      rows.push({
        time: solver.time, error: Math.sqrt(difference / norm), spectrumError: Math.sqrt(spectral / K),
        energy: total(model) / total(exact), tail: total(model.subarray(Math.ceil(0.75 * K))) / total(exact.subarray(Math.ceil(0.75 * K))),
        // Energy in the band below the absorbing layer, where the p = 8 profile barely acts.
        mid: total(model.subarray(Math.ceil(0.5 * K), Math.floor(0.8 * K) + 1)) / total(exact.subarray(Math.ceil(0.5 * K), Math.floor(0.8 * K) + 1)),
        resolvedEnergy: total(model),
      });
    }
    const diagnostics = (closure as { diagnostics?: unknown } | null)?.diagnostics ?? null;
    console.log(JSON.stringify({ case: id, n, K, closure: spec, finite: solver.isFinite(), seconds: (performance.now() - began) / 1000, diagnostics, rows }));
  }
}

const [command, id, n, ...specs] = process.argv.slice(2);
if (command === 'truth' && id in CASES) truth(id);
else if (command === 'apriori' && id in CASES && n) apriori(id, [n, ...specs]);
else if (command === 'les' && id in CASES && Number(n) > 0 && specs.length > 0) les(id, Number(n), specs);
else {
  console.error(`usage: subgrid-3d.ts truth <case> | apriori <case> <closure>… | les <case> <n> <closure>…   cases: ${Object.keys(CASES).join(', ')}`);
  process.exit(1);
}
