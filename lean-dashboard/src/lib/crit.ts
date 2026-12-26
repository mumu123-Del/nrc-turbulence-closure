/** u0(x) = Σ a cos(k·x) + b sin(k·x), period 2π. */
export type Mode = { k: [number, number, number]; a: [number, number, number]; b: [number, number, number] };

export const CONSTANT = 47 / 125;

const dot = (x: number[], y: number[]) => x[0] * y[0] + x[1] * y[1] + x[2] * y[2];

export function analyse(modes: Mode[]) {
  // merge k and -k (cos is even, sin is odd)
  const merged = new Map<string, Mode>();
  for (const m of modes) {
    const first = m.k.find((v) => v !== 0);
    if (first === undefined) continue; // mean flow: removed by a Galilean boost
    const s = first > 0 ? 1 : -1;
    const k = m.k.map((v) => s * v || 0) as Mode["k"];
    const key = k.join(",");
    const cur = merged.get(key) ?? { k, a: [0, 0, 0], b: [0, 0, 0] };
    for (let i = 0; i < 3; i++) {
      cur.a[i] += m.a[i];
      cur.b[i] += s * m.b[i];
    }
    merged.set(key, cur);
  }
  let crit = 0;
  let projected = false;
  for (const { k, a, b } of merged.values()) {
    const k2 = dot(k, k);
    let sq = 0;
    for (const v of [a, b]) {
      const along = dot(k, v) / k2;
      if (Math.abs(dot(k, v)) > 1e-9) projected = true;
      const p = v.map((x, i) => x - along * k[i]);
      sq += dot(p, p);
    }
    crit += Math.sqrt(sq / k2);
  }
  return { crit, projected };
}

export function parseModes(input: unknown): Mode[] | null {
  if (!Array.isArray(input) || input.length === 0 || input.length > 64) return null;
  const vec = (v: unknown, int: boolean) =>
    Array.isArray(v) &&
    v.length === 3 &&
    v.every((x) => typeof x === "number" && Number.isFinite(x) && Math.abs(x) <= 1e6 && (!int || Number.isInteger(x)));
  return input.every((m) => m && vec(m.k, true) && vec(m.a, false) && vec(m.b, false)) ? (input as Mode[]) : null;
}
