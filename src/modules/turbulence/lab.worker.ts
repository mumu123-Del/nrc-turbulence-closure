import {
  DynamicSmagorinskyClosure, JansenHeldClosure, LeithClosure, NonReflectingClosure,
} from '@/lib/turbulence/closures';
import { FLOWS, compare, spectralAmplitude, type FlowId } from '@/lib/turbulence/experiments';
import { VorticitySolver, randomVorticity, type Closure, type FlowConfig } from '@/lib/turbulence/solver';
import { SpectralGrid, invariants, prefixCount } from '@/lib/turbulence/spectral';
import {
  BASELINE_CUTOFF, DISPLAY_SIZE, DNS_GRID, LES_GRID, NRC_CUTOFF, VISCOSITY,
  type BaselineId, type FromWorker, type ModelStatus, type ToWorker,
} from './protocol';

// The browser DNS has half the resolution of the published benchmark, so the
// viscosity is larger and the small-scale forcing moves to k = 10.
const DNS_CUTOFF = 85;
const SCORED_CUTOFF = 20;
const LAB: Record<FlowId, { span: number; frame: number; settle: number }> = {
  decay: { span: 6, frame: 0.05, settle: 2 },
  forced: { span: 6, frame: 0.05, settle: 1.5 },
  small: { span: 3, frame: 0.025, settle: 1.5 },
  beta: { span: 5, frame: 0.04, settle: 1 },
};

const scope = self as unknown as {
  onmessage: ((event: MessageEvent<ToWorker>) => void) | null;
  postMessage(message: FromWorker, transfer?: Transferable[]): void;
};

let paused = false;
let started = false;
const breathe = () => new Promise<void>((resolve) => setTimeout(resolve));
const pausePoint = async () => {
  do await new Promise<void>((resolve) => setTimeout(resolve, paused ? 80 : 0));
  while (paused);
};

function labFlow(id: FlowId): FlowConfig {
  const { flow } = FLOWS[id];
  const forcing = flow.forcing && id === 'small' ? { ...flow.forcing, wavenumber: 10 } : flow.forcing;
  return { ...flow, viscosity: VISCOSITY, forcing };
}

function baselineClosure(id: BaselineId, amplitude: number): Closure | null {
  switch (id) {
    case 'jansen-held':
      return new JansenHeldClosure(BASELINE_CUTOFF, amplitude);
    case 'leith':
      return new LeithClosure(BASELINE_CUTOFF, amplitude);
    case 'dynamic-smagorinsky':
      return new DynamicSmagorinskyClosure(BASELINE_CUTOFF, LES_GRID);
    case 'none':
      return null;
  }
}

async function simulate({ flow: id, baseline, seed }: Extract<ToWorker, { type: 'start' }>) {
  const flow = labFlow(id);
  const { span, frame, settle } = LAB[id];
  const { peak, energy, spinUp } = FLOWS[id];
  const progress = (value: number) => scope.postMessage({ type: 'prepare', progress: value });
  const spinShare = spinUp > 0 ? 0.35 : 0;

  let initial = randomVorticity(seed * 101 + 7, 40, id === 'small' ? 5 : peak, energy);
  if (spinUp > 0) {
    const spin = new VorticitySolver({ flow, K: NRC_CUTOFF, n: LES_GRID, closure: new NonReflectingClosure(NRC_CUTOFF) });
    spin.setState(initial);
    for (let t = 0; t < spinUp; t++) {
      spin.advance(1);
      progress((spinShare * (t + 1)) / spinUp);
      await breathe();
    }
    initial = spin.state;
  }

  const dns = new VorticitySolver({ flow, K: DNS_CUTOFF, n: DNS_GRID });
  dns.setState(initial);
  const parts = Math.round(settle / 0.05);
  for (let i = 0; i < parts; i++) {
    dns.advance(0.05);
    progress(spinShare + ((1 - spinShare) * (i + 1)) / parts);
    await pausePoint();
  }

  const from = (flow.forcing?.wavenumber ?? peak) + 3;
  const amplitude = spectralAmplitude(dns.state, dns.table, VISCOSITY, from, 26);
  const nrcClosure = new NonReflectingClosure(NRC_CUTOFF);
  const models = {
    baseline: new VorticitySolver({ flow, K: BASELINE_CUTOFF, n: LES_GRID, closure: baselineClosure(baseline, amplitude) }),
    nrc: new VorticitySolver({ flow, K: NRC_CUTOFF, n: LES_GRID, closure: nrcClosure }),
  };
  const elapsed = { baseline: 0, nrc: 0 };
  models.baseline.setState(dns.state);
  models.nrc.setState(dns.state);

  const scored = prefixCount(dns.table, SCORED_CUTOFF);
  const display = new SpectralGrid(DISPLAY_SIZE, DNS_CUTOFF);
  const size = 2 * display.table.count;
  const [a, b, c] = [new Float64Array(size), new Float64Array(size), new Float64Array(size)];
  const scale = 2.6 * Math.sqrt(2 * invariants(dns.state, dns.table).enstrophy);

  const status = (key: 'baseline' | 'nrc', time: number): ModelStatus => {
    const { state } = models[key];
    const score = compare(state, dns.state, scored);
    const model = invariants(state, dns.table, scored);
    const truth = invariants(dns.state, dns.table, scored);
    return {
      ...score,
      energyBias: model.energy / truth.energy - 1,
      enstrophyBias: model.enstrophy / truth.enstrophy - 1,
      cost: time > 0 ? elapsed[key] / time : 0,
    };
  };

  const frames = Math.round(span / frame);
  for (let i = 0; i <= frames; i++) {
    if (i > 0) {
      dns.advance(frame);
      for (const key of ['baseline', 'nrc'] as const) {
        const began = performance.now();
        models[key].advance(frame);
        elapsed[key] += performance.now() - began;
        if (!models[key].isFinite()) throw new Error('数值积分发散，请更换初始场。');
      }
    }
    a.set(dns.state);
    b.fill(0);
    b.set(models.baseline.state);
    c.fill(0);
    c.set(models.nrc.state);
    display.synthesize(a, b, display.table.count);
    const reference = Float32Array.from(display.re);
    const conventional = Float32Array.from(display.im);
    display.synthesize(c, null, display.table.count);
    const proposed = Float32Array.from(display.re);
    const time = i * frame;
    scope.postMessage(
      {
        type: 'frame', time, span, scale,
        fields: [reference, conventional, proposed],
        baseline: status('baseline', time),
        nrc: status('nrc', time),
        speed: nrcClosure.speed,
      },
      [reference.buffer, conventional.buffer, proposed.buffer]
    );
    await pausePoint();
  }
  scope.postMessage({ type: 'done' });
}

scope.onmessage = ({ data }) => {
  if (data.type === 'pause') {
    paused = data.paused;
  } else if (!started) {
    started = true;
    simulate(data).catch((error: unknown) => {
      scope.postMessage({ type: 'error', message: error instanceof Error ? error.message : '计算中断，请重新开始。' });
    });
  }
};
