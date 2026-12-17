// Atmosphere, breakup-model counts and collision outcome rules.
// Ports of atmosphere.py, breakup.py and collisions.py; units as there:
// altitude in km, density in kg/m^3, mass in kg, radius in m, speed in km/s.

export const S = 0;
export const D = 1;
export const N = 2;

const KM_PER_M = 1e-3;
const CATASTROPHIC_J_PER_KG = 40e3;

export interface AtmosphereTable {
  base_altitude_km: number[];
  nominal_density: number[];
  scale_height_km: number[];
}

/** Static exponential atmosphere (Vallado 2013, Table 8-4). */
export function exponentialDensity(h: number, atm: AtmosphereTable): number {
  const base = atm.base_altitude_km;
  let i = 0;
  while (i + 1 < base.length && base[i + 1] <= h) i++;
  return atm.nominal_density[i] * Math.exp(-(h - base[i]) / atm.scale_height_km[i]);
}

/** |da/dt| per unit ballistic coefficient [km/yr per (m^2/kg)] for a circular orbit at altitude h. */
export function decaySpeed(
  h: number,
  atm: AtmosphereTable,
  c: { mu_earth_m3_s2: number; r_earth_km: number; seconds_per_year: number },
): number {
  const aM = (c.r_earth_km + h) / KM_PER_M;
  return exponentialDensity(h, atm) * Math.sqrt(c.mu_earth_m3_s2 * aM) * c.seconds_per_year * KM_PER_M;
}

function isCatastrophic(ma: number, mb: number, v: number): boolean {
  const mt = Math.max(ma, mb);
  const mp = Math.min(ma, mb);
  const vm = v * 1e3;
  return (0.5 * mp * vm * vm) / mt >= CATASTROPHIC_J_PER_KG;
}

/** NASA breakup model, fragments >= lc from a collision (Krisko 2011, Eqs. 2-4). */
export function collisionFragments(ma: number, mb: number, v: number, catastrophic: boolean, lc: number): number {
  const mp = Math.min(ma, mb);
  const m = catastrophic ? ma + mb : mp * v * v;
  return 0.1 * m ** 0.75 * lc ** -1.71;
}

/** NASA breakup model, fragments >= lc from an explosion (Krisko 2011, Eq. 1). */
export function explosionFragments(scale: number, lc: number): number {
  return 6 * scale * lc ** -1.6;
}

export interface Reaction {
  i: number;
  j: number;
  multiplier: number;
  /** Change of (S, D, N) per collision. */
  change: [number, number, number];
}

function avoidance(i: number, j: number, aPair: number, a: number): number {
  if (i === S && j === S) return aPair;
  if (i === S || j === S) return a;
  return 1;
}

/** Outcomes from the NASA breakup model with the 40 J/g threshold (collisions.breakup_model_reactions). */
export function breakupModelReactions(
  mass: number[],
  v: number,
  aPair: number,
  a: number,
  lc: number,
  fragmentScale: number,
): Reaction[] {
  const out: Reaction[] = [];
  for (let i = 0; i < 3; i++) {
    for (let j = i; j < 3; j++) {
      const target = mass[i] >= mass[j] ? i : j;
      const proj = target === i ? j : i;
      const cat = isCatastrophic(mass[i], mass[j], v);
      const change: [number, number, number] = [0, 0, 0];
      if (cat) {
        change[i] -= 1;
        change[j] -= 1;
      } else {
        change[proj] -= 1;
        if (target === S) {
          change[S] -= 1;
          change[D] += 1;
        }
      }
      change[N] += fragmentScale * collisionFragments(mass[i], mass[j], v, cat, lc);
      out.push({ i, j, multiplier: avoidance(i, j, aPair, a) * (i === j ? 0.5 : 1), change });
    }
  }
  return out;
}

/** The MOCAT-3 outcome matrix as published (D'Ambrosio et al. 2022, Eqs. 16-18; collisions.mocat3_reactions). */
export function mocat3Reactions(
  mass: number[],
  v: number,
  aPair: number,
  a: number,
  delta: number,
  lc: number,
  fragmentScale: number,
): Reaction[] {
  const nf = (i: number, j: number, cat: boolean) => fragmentScale * collisionFragments(mass[i], mass[j], v, cat, lc);
  return [
    { i: S, j: S, multiplier: aPair, change: [-1, 0, nf(S, S, true)] },
    { i: S, j: D, multiplier: a, change: [-1, 0, nf(S, D, true)] },
    { i: S, j: D, multiplier: delta, change: [-1, 1, 0] },
    { i: S, j: N, multiplier: a, change: [-1, 0, nf(S, N, false)] },
    { i: S, j: N, multiplier: delta, change: [-1, 1, 0] },
    { i: D, j: D, multiplier: 1, change: [0, -1, nf(D, D, true)] },
    { i: D, j: N, multiplier: 1, change: [0, -1, nf(D, N, false)] },
    { i: N, j: N, multiplier: 1, change: [0, 0, nf(N, N, false)] },
  ];
}

/** Kinetic-gas rate coefficient pi (r_i + r_j)^2 v / V [1/yr] (collisions.collision_rate_coefficient). */
export function collisionRateCoefficient(ri: number, rj: number, v: number, volumeKm3: number, secondsPerYear: number) {
  const r = (ri + rj) * KM_PER_M;
  return (Math.PI * r * r * v * secondsPerYear) / volumeKm3;
}
