/** X⁻¹ norm (sum over k of |û(k)|/|k|) of a few explicit periodic data with amplitude 1, frequency 1. */
export const PRESETS = {
  taylorGreen: { label: "Taylor–Green 涡", formula: "A(sin x cos y cos z, −cos x sin y cos z, 0)", unit: Math.sqrt(2 / 3) },
  abc: { label: "ABC 流 (A=B=C)", formula: "A(sin z + cos y, sin x + cos z, sin y + cos x)", unit: 3 * Math.SQRT2 },
  shear: { label: "剪切流", formula: "(A sin y, 0, 0)", unit: 1 },
} as const;

export type Preset = keyof typeof PRESETS;

export function evaluate(preset: Preset, amplitude: number, frequency: number, viscosity: number) {
  const critNorm = (PRESETS[preset].unit * Math.abs(amplitude)) / frequency;
  return { critNorm, covered: (47 / 125) * critNorm < viscosity };
}
