// Resumable forced 3-D turbulence, for runs longer than one session.
//
// The state (float32) and the accumulated statistics are written after every half time unit, so a
// run can be stopped at any moment and continued from the repository. A state saved on a coarser
// grid loads exactly into a finer one, because a smaller truncation is a prefix of the mode list.
//
// Usage: node --import tsx scripts/forced-3d.ts <n> <viscosity> <until> <out> [from] [average-after] [les]
//   <out>            directory for state.bin and stats.json; resumes from it if it exists
//   [from]           directory whose state.bin starts the run when <out> is empty ("-" for none)
//   [average-after]  samples before this model time are not averaged (default 0)
//   [les]            "les" or "les:<p>" adds CascadeClosure3 with layer (k/K)^2p, p = 8 if omitted
import { existsSync, mkdirSync, readFileSync, renameSync, writeFileSync } from 'node:fs';
import { seededRandom } from '../src/lib/turbulence/solver';
import { CascadeClosure3, Solver3, moments3 } from '../src/lib/turbulence/solver3';
import { modes3, prefix3 } from '../src/lib/turbulence/spectral3';

const [nArg, nuArg, untilArg, out, from = '-', afterArg = '0', model = 'dns'] = process.argv.slice(2);
if (!out) throw new Error('usage: forced-3d.ts <n> <viscosity> <until> <out> [from] [average-after] [les:<p>[:<ln(1/R)>]]');
const [n, viscosity, until, after] = [Number(nArg), Number(nuArg), Number(untilArg), Number(afterArg)];
const K = Math.floor(n / 3);
const closure = model.startsWith('les')
  ? new CascadeClosure3(modes3(K), model.includes(':') ? { order: Number(model.split(':')[1]) } : {})
  : null;
const solver = new Solver3({ n, K, flow: { viscosity }, closure });
const { modes } = solver;
const low = prefix3(modes, 2.5);
const shells = K + 1;
let stats = { n, K, viscosity, time: 0, samples: 0, sumE: new Array<number>(shells).fill(0), sumPi: new Array<number>(shells).fill(0), sumPiSq: new Array<number>(shells).fill(0), sumDissipation: 0, history: [] as { time: number; energy: number; dissipation: number }[] };

function loadState(dir: string) {
  const raw = readFileSync(`${dir}/state.bin`);
  const data = new Float32Array(raw.buffer.slice(raw.byteOffset, raw.byteOffset + raw.length));
  const length = data.length / 3;
  solver.setState([0, 1, 2].map((c) => Float64Array.from(data.subarray(c * length, (c + 1) * length))) as [Float64Array, Float64Array, Float64Array]);
}

mkdirSync(out, { recursive: true });
if (existsSync(`${out}/stats.json`)) {
  stats = JSON.parse(readFileSync(`${out}/stats.json`, 'utf8'));
  loadState(out);
} else if (from !== '-') {
  loadState(from);
  stats.time = JSON.parse(readFileSync(`${from}/stats.json`, 'utf8')).time;
} else {
  const random = seededRandom(7);
  for (let m = 1; m < prefix3(modes, 8); m++) {
    const k = Math.sqrt(modes.k2[m]);
    for (const u of solver.state) {
      u[2 * m] = k * k * Math.exp(-((k / 3) ** 2)) * (random() - 0.5);
      u[2 * m + 1] = k * k * Math.exp(-((k / 3) ** 2)) * (random() - 0.5);
    }
  }
  solver.project(solver.state);
  // Unit energy. An unnormalised start carries two orders of magnitude more than the forced state
  // and forces tiny time steps until it has decayed.
  const scale = Math.sqrt(1 / moments3(solver.state, modes).energy);
  for (const u of solver.state) for (let i = 0; i < u.length; i++) u[i] *= scale;
}

/** The energy of the modes |k| ≤ 2.5 is held at 0.5; the shells above are not touched. */
function pin() {
  const factor = Math.sqrt(0.5 / moments3(solver.state, modes, low).energy);
  for (const u of solver.state) for (let i = 0; i < 2 * low; i++) u[i] *= factor;
}

function save() {
  const size = solver.state[0].length;
  const data = new Float32Array(3 * size);
  solver.state.forEach((u, c) => data.set(u, c * size));
  writeFileSync(`${out}/state.tmp`, new Uint8Array(data.buffer));
  renameSync(`${out}/state.tmp`, `${out}/state.bin`);
  writeFileSync(`${out}/stats.tmp`, JSON.stringify(stats));
  renameSync(`${out}/stats.tmp`, `${out}/stats.json`);
}

pin();
const began = performance.now();
while (stats.time < until - 1e-9) {
  // RK4 is stable up to |u|·K·dt = 2.83.
  solver.advance(0.5, 2.3, 0.05);
  pin();
  stats.time += 0.5;
  const { energy, enstrophy } = moments3(solver.state, modes);
  const dissipation = 2 * viscosity * enstrophy;
  stats.history.push({ time: stats.time, energy, dissipation });
  if (stats.time > after) {
    solver.measure();
    const e = new Float64Array(shells);
    const transfer = new Float64Array(shells);
    for (let m = 0; m < modes.count; m++) {
      const shell = Math.round(Math.sqrt(modes.k2[m]));
      if (shell >= shells) continue;
      let p = 0;
      for (const u of solver.state) p += u[2 * m] ** 2 + u[2 * m + 1] ** 2;
      e[shell] += (m === 0 ? 0.5 : 1) * p;
      transfer[shell] += solver.transfer[m];
    }
    // Π(k) is the flux through the boundary of shell k, i.e. through the wavenumber k + 1/2.
    let cumulative = 0;
    for (let k = 0; k < shells; k++) {
      cumulative -= transfer[k];
      stats.sumE[k] += e[k];
      stats.sumPi[k] += cumulative;
      stats.sumPiSq[k] += cumulative * cumulative;
    }
    stats.sumDissipation += dissipation;
    stats.samples++;
  }
  save();
  process.stderr.write(`t=${stats.time.toFixed(1)} E=${energy.toFixed(3)} eps=${dissipation.toFixed(3)} samples=${stats.samples} ${((performance.now() - began) / 60000).toFixed(1)} min\n`);
}
