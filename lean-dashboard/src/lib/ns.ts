export type Vec = [number, number, number];
export type C3 = { re: Vec; im: Vec };
export type Mode = { k: Vec; a: C3 };

export const LAMBDA = 47 / 125;
export const PREPRINT = 2 / (3 * Math.sqrt(3));

const dot = (a: Vec, b: Vec) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const sub = (a: Vec, b: Vec, s: number): Vec => [a[0] - s * b[0], a[1] - s * b[1], a[2] - s * b[2]];
const size = (a: C3) => Math.sqrt(dot(a.re, a.re) + dot(a.im, a.im));
const project = (k: Vec, v: Vec): Vec => sub(v, k, dot(k, v) / dot(k, k));

export const tri = (x: number) => 1 - 4 * Math.abs(x - Math.round(x));
export const G = (t: number) => 0.5 / Math.sqrt(1 + Math.exp(-2 * t));
export const aw = (t: number) => 0.016 * tri(t / 0.7) + 0.004 * tri(t / 0.35);

export type Family = "random" | "taylor-green" | "shear" | "two-shell";

function rng(seed: number) {
  let s = seed >>> 0 || 1;
  return () => {
    s ^= s << 13; s >>>= 0;
    s ^= s >>> 17;
    s ^= s << 5; s >>>= 0;
    return s / 4294967296;
  };
}

/** Real, divergence-free field: every mode k is accompanied by -k with the conjugate amplitude. */
export function makeField(family: Family, seed: number): Mode[] {
  const out = new Map<string, Mode>();
  const add = (k: Vec, re: Vec, im: Vec) => {
    if (!dot(k, k)) return;
    const a = { re: project(k, re), im: project(k, im) };
    if (size(a) < 1e-12) return;
    out.set(k.join(), { k, a });
    const m: Vec = [0 - k[0], 0 - k[1], 0 - k[2]];
    out.set(m.join(), { k: m, a: { re: a.re, im: [-a.im[0], -a.im[1], -a.im[2]] } });
  };
  const r = rng(seed);
  const g = (): Vec => [2 * r() - 1, 2 * r() - 1, 2 * r() - 1];
  if (family === "shear") add([1, 0, 0], [0, 1, 0], [0, 0, 0]);
  else if (family === "taylor-green") {
    // (sin x cos y cos z, -cos x sin y cos z, 0)
    for (const sy of [1, -1]) for (const sz of [1, -1])
      add([1, sy, sz], [0, 0, 0], [-1 / 8, sy / 8, 0]);
  } else if (family === "two-shell") {
    // two wavelength groups with length ratio close to sqrt(2)
    for (const k of [[2, 0, 0], [0, 2, 0], [0, 0, 2], [2, 2, 0], [0, 2, 2], [2, 0, 2], [2, -2, 0]] as Vec[])
      add(k, g(), g());
  } else {
    for (let i = 0; i < 24; i++) {
      const k = g().map((x) => Math.round(3 * x)) as Vec;
      add(k, g(), g());
    }
  }
  return [...out.values()];
}

/** Exact evaluation of the three norms for a finite Fourier field. */
export function evaluate(field: Mode[]) {
  let low = 0, high = 0;
  for (const m of field) {
    const len = Math.sqrt(dot(m.k, m.k));
    low += size(m.a) / len;
    high += size(m.a) * len;
  }
  const conv = new Map<string, { k: Vec; v: C3 }>();
  for (const p of field)
    for (const q of field) {
      const k: Vec = [p.k[0] + q.k[0], p.k[1] + q.k[1], p.k[2] + q.k[2]];
      if (!dot(k, k)) continue;
      const cr = dot(k, p.a.re), ci = dot(k, p.a.im);
      const br = project(k, q.a.re), bi = project(k, q.a.im);
      const key = k.join();
      let e = conv.get(key);
      if (!e) conv.set(key, (e = { k, v: { re: [0, 0, 0], im: [0, 0, 0] } }));
      for (let i = 0; i < 3; i++) {
        e.v.re[i] += cr * br[i] - ci * bi[i];
        e.v.im[i] += cr * bi[i] + ci * br[i];
      }
    }
  let nonlinear = 0;
  for (const { k, v } of conv.values()) nonlinear += size(v) / Math.sqrt(dot(k, k));
  return { modes: field.length, low, high, nonlinear, ratio: low * high > 0 ? nonlinear / (low * high) : 0 };
}
