// What the controls mean: slider definitions on the ranges of priors.py, and
// the mapping from a page setting to the model's inputs.

import { MODEL_DATA, type InputRange } from './model/data';
import type { AddedFleet, Inputs, Rule } from './model/system';

export type DragMode = 'fitted' | 'ranges';

export type SliderName =
  | 'disposal_constellation'
  | 'disposal_other'
  | 'explosion_rate'
  | 'fragment_scale'
  | 'alpha_active'
  | 'solar_amplitude'
  | 'lifetime'
  | 'alpha_active_pair'
  | 'delta';

/** Launches on top of the 2021-2025 rate: none, a sourced preset, or a custom fleet. */
export interface FleetSetting {
  preset: string; // 'none', a preset id, or 'custom'
  n: number;
  lo: number; // km
  hi: number; // km
  years: number;
}

export interface Settings {
  rule: Rule;
  drag: DragMode;
  fleet: FleetSetting;
  /** Divide the explosion rate by fragments per breakup, which keeps the catalogued explosion fragments fixed. */
  tie: boolean;
  values: Record<SliderName, number>;
}

export interface SliderSpec {
  name: SliderName;
  title: string;
  help: string;
  range: InputRange;
  format: (v: number) => string;
  advanced?: boolean;
}

const range = (name: string): InputRange => {
  const r = MODEL_DATA.inputs.find((i) => i.name === name);
  if (!r) throw new Error(`no range for ${name}`);
  return r;
};

const fixed = (digits: number) => (v: number) => v.toFixed(digits);

/** a × 10^b with a superscript exponent. */
export function scientific(v: number, digits = 1): string {
  const e = Math.floor(Math.log10(v));
  const m = v / 10 ** e;
  const sup = String(e)
    .replace('-', '⁻')
    .replace(/\d/g, (d) => '⁰¹²³⁴⁵⁶⁷⁸⁹'[Number(d)]);
  return `${m.toFixed(digits)} × 10${sup}`;
}

const conShare = Math.round(100 * MODEL_DATA.constellation_launch_share);

export const SLIDERS: SliderSpec[] = [
  {
    name: 'disposal_constellation',
    title: 'Disposal, constellations',
    help: `Share of Starlink, OneWeb, Kuiper, Qianfan and Guowang satellites removed by a manoeuvre at end of life. These are ${conShare}% of the payloads the projection launches.`,
    range: range('disposal_constellation'),
    format: fixed(3),
  },
  {
    name: 'disposal_other',
    title: 'Disposal, other satellites',
    help: 'Share of all other satellites removed at end of life. The rest stay in orbit as derelicts.',
    range: range('disposal_other'),
    format: fixed(2),
  },
  {
    name: 'explosion_rate',
    title: 'Explosion rate',
    help: 'Chance per year that a derelict rocket stage or dead satellite breaks up.',
    range: range('explosion_rate'),
    format: (v) => `${scientific(v)}/yr`,
  },
  {
    name: 'fragment_scale',
    title: 'Fragments per breakup',
    help: 'Multiplier on the NASA standard breakup model’s count of fragments of 10 cm and larger.',
    range: range('fragment_scale'),
    format: (v) => `× ${v.toFixed(2)}`,
  },
  {
    name: 'alpha_active',
    title: 'Collisions not avoided',
    help: 'Share of collisions between an active satellite and a derelict or fragment that manoeuvres do not prevent.',
    range: range('alpha_active'),
    format: fixed(3),
  },
  {
    name: 'solar_amplitude',
    title: 'Solar-cycle amplitude',
    help: 'Size of the 11-year swing in air density. Its mean over a cycle is the same for every amplitude, so the long-run decay barely changes (Finding 1).',
    range: range('solar_amplitude'),
    format: fixed(2),
  },
  {
    name: 'lifetime',
    title: 'Lifetime',
    help: 'Years a satellite operates before its end of life.',
    range: range('lifetime'),
    format: (v) => `${v.toFixed(1)} years`,
    advanced: true,
  },
  {
    name: 'alpha_active_pair',
    title: 'Not avoided, active pairs',
    help: 'Share of collisions between two active satellites that manoeuvres do not prevent.',
    range: range('alpha_active_pair'),
    format: (v) => scientific(v),
    advanced: true,
  },
  {
    name: 'delta',
    title: 'Disabling ratio δ (MOCAT-3)',
    help: 'MOCAT-3 disables an active satellite this many times as often as it destroys one.',
    range: range('delta'),
    format: fixed(1),
    advanced: true,
  },
];

export const SLIDER_STEPS = 200;

export function toPosition(spec: SliderSpec, v: number): number {
  const { low, high, scale } = spec.range;
  const u = scale === 'log' ? Math.log(v / low) / Math.log(high / low) : (v - low) / (high - low);
  return Math.round(u * SLIDER_STEPS);
}

export function fromPosition(spec: SliderSpec, pos: number): number {
  const { low, high, scale } = spec.range;
  const u = pos / SLIDER_STEPS;
  return scale === 'log' ? low * Math.exp(u * Math.log(high / low)) : low + u * (high - low);
}

export function defaultSettings(): Settings {
  const values = Object.fromEntries(SLIDERS.map((s) => [s.name, s.range.nominal])) as Record<SliderName, number>;
  return { rule: 'breakup_model', drag: 'fitted', tie: true, values, fleet: { preset: 'none', n: 30000, lo: 500, hi: 600, years: 10 } };
}

/** Drag inputs (B_N, B_D, density scale) of the central run. */
export function centralDrag(mode: DragMode): number[] {
  const d = MODEL_DATA.drag_draws;
  return mode === 'fitted' ? d.posterior_median : d.ranges_nominal;
}

export function dragDraws(mode: DragMode): number[][] {
  const d = MODEL_DATA.drag_draws;
  return mode === 'fitted' ? d.posterior : d.ranges;
}

export function effectiveExplosionRate(s: Settings): number {
  return s.tie ? s.values.explosion_rate / s.values.fragment_scale : s.values.explosion_rate;
}

export function inputsFor(s: Settings, drag: number[]): Inputs {
  const v = s.values;
  return {
    fragment_scale: v.fragment_scale,
    ballistic_N: drag[0],
    ballistic_D: drag[1],
    density_scale: drag[2],
    solar_amplitude: v.solar_amplitude,
    explosion_rate: effectiveExplosionRate(s),
    lifetime: v.lifetime,
    disposal_constellation: v.disposal_constellation,
    disposal_other: v.disposal_other,
    alpha_active: v.alpha_active,
    alpha_active_pair: v.alpha_active_pair,
    delta: v.delta,
  };
}

/** The added fleets for a setting (empty for the study's constant launch rate). */
export function fleetsFor(s: Settings): AddedFleet[] {
  const f = s.fleet;
  if (f.preset === 'none') return [];
  if (f.preset !== 'custom') return MODEL_DATA.launch_presets.filter((p) => p.id === f.preset);
  const e = MODEL_DATA.edges_km;
  const weights = Array.from({ length: e.length - 1 }, (_, k) => {
    const c = 0.5 * (e[k] + e[k + 1]);
    return c >= f.lo && c <= f.hi ? 1 : 0;
  });
  return weights.some((w) => w > 0) ? [{ n: f.n, years: f.years, weights }] : [];
}
