// Right-hand side and Jacobian of the multi-shell source-sink model, a port
// of SourceSinkModel in model.py together with projection.parameters.
//
// The state is ordered shell by shell: y[3k + s] is species s (0 active
// satellites, 1 derelicts, 2 fragments) in shell k, lowest shell first. With
// this order the Jacobian has two diagonals below the main one and three
// above (drag moves objects from shell k + 1 into shell k).

import { MODEL_DATA, type ModelData } from './data';
import {
  D,
  N,
  S,
  breakupModelReactions,
  collisionRateCoefficient,
  decaySpeed,
  explosionFragments,
  mocat3Reactions,
} from './physics';

export type Rule = 'breakup_model' | 'mocat3';

/** Input values, named as in priors.py. */
export interface Inputs {
  fragment_scale: number;
  ballistic_N: number;
  ballistic_D: number;
  density_scale: number;
  solar_amplitude: number;
  explosion_rate: number;
  lifetime: number;
  disposal_constellation: number;
  disposal_other: number;
  alpha_active: number;
  alpha_active_pair: number;
  delta: number;
}

/**
 * A fleet launched on top of the 2021-2025 rate (projection.AddedFleet in the
 * Python package): n satellites deployed at n/years per year for the first
 * `years` years, spread over the shells by `weights`, then replaced at
 * n/lifetime; disposed of with the constellation disposal fraction.
 */
export interface AddedFleet {
  n: number;
  weights: number[];
  years: number;
}

export const LOWER_BANDWIDTH = 2;
export const UPPER_BANDWIDTH = 3;
const SOLAR_PERIOD_YR = 11;

export class SourceSink {
  readonly K: number;
  readonly n: number;
  private readonly baseS: Float64Array;
  private readonly launchD: Float64Array;
  private readonly baseP: Float64Array; // P_M per shell for the base launch stream
  private readonly fleets: AddedFleet[];
  private readonly pCon: number;
  private readonly lifetime: number;
  // Launches and 1 - P_M at the current time; they change only when a fleet
  // moves from deployment to replacement.
  private launchS: Float64Array;
  private keep: Float64Array;
  private phase = -1;
  private readonly invLife: number;
  /** Drag rate at unit density factor [1/yr], index 3k + s. */
  private readonly dragBase: Float64Array;
  private readonly explosion: number;
  private readonly nExplosion: number;
  private readonly ri: Int32Array;
  private readonly rj: Int32Array;
  private readonly change: Float64Array; // (R, 3)
  private readonly kappa: Float64Array; // (R, K)
  private readonly densityScale: number;
  private readonly amplitude: number;

  constructor(v: Inputs, rule: Rule, data: ModelData = MODEL_DATA, fleets: AddedFleet[] = []) {
    const sp = data.species;
    const edges = data.edges_km;
    const K = edges.length - 1;
    this.K = K;
    this.n = 3 * K;
    this.baseS = Float64Array.from(data.launch_S);
    this.launchD = Float64Array.from(data.launch_D);
    this.baseP = Float64Array.from(
      data.constellation_share,
      (c) => c * v.disposal_constellation + (1 - c) * v.disposal_other,
    );
    this.fleets = fleets.map((f) => {
      const sum = f.weights.reduce((a, b) => a + b, 0);
      return { ...f, weights: f.weights.map((w) => w / sum) };
    });
    this.pCon = v.disposal_constellation;
    this.lifetime = v.lifetime;
    this.launchS = new Float64Array(K);
    this.keep = new Float64Array(K);
    this.setTime(0);
    this.invLife = 1 / v.lifetime;
    this.densityScale = v.density_scale;
    this.amplitude = v.solar_amplitude;

    const ballistic = [0, v.ballistic_D, v.ballistic_N];
    this.dragBase = new Float64Array(this.n);
    const rE = data.constants.r_earth_km;
    const volumes: number[] = [];
    for (let k = 0; k < K; k++) {
      const lo = edges[k];
      const hi = edges[k + 1];
      const w = hi - lo;
      const speed = decaySpeed(0.5 * (lo + hi), data.atmosphere, data.constants);
      for (let s = 0; s < 3; s++) {
        this.dragBase[3 * k + s] = sp.drag_free[s] ? 0 : (ballistic[s] * speed) / w;
      }
      volumes.push((4 / 3) * Math.PI * ((rE + hi) ** 3 - (rE + lo) ** 3));
    }

    this.explosion = v.explosion_rate;
    this.nExplosion = v.fragment_scale * explosionFragments(sp.explosion_scale, sp.min_fragment_length_m);

    const reactions =
      rule === 'breakup_model'
        ? breakupModelReactions(sp.mass_kg, sp.v_rel_km_s, v.alpha_active_pair, v.alpha_active,
            sp.min_fragment_length_m, v.fragment_scale)
        : mocat3Reactions(sp.mass_kg, sp.v_rel_km_s, v.alpha_active_pair, v.alpha_active, v.delta,
            sp.min_fragment_length_m, v.fragment_scale);
    const R = reactions.length;
    this.ri = Int32Array.from(reactions, (r) => r.i);
    this.rj = Int32Array.from(reactions, (r) => r.j);
    this.change = new Float64Array(3 * R);
    this.kappa = new Float64Array(R * K);
    reactions.forEach((r, q) => {
      this.change.set(r.change, 3 * q);
      for (let k = 0; k < K; k++) {
        this.kappa[q * K + k] =
          r.multiplier *
          collisionRateCoefficient(sp.radius_m[r.i], sp.radius_m[r.j], sp.v_rel_km_s, volumes[k],
            data.constants.seconds_per_year);
      }
    });
  }

  /** Update launches and disposal for time t (as projection.parameters does with added fleets). */
  private setTime(t: number): void {
    let phase = 0;
    this.fleets.forEach((f, i) => {
      if (t >= f.years) phase |= 1 << i;
    });
    if (phase === this.phase) return;
    this.phase = phase;
    for (let k = 0; k < this.K; k++) {
      let extra = 0;
      for (const f of this.fleets) extra += (t < f.years ? f.n / f.years : f.n / this.lifetime) * f.weights[k];
      const base = this.baseS[k];
      const total = base + extra;
      this.launchS[k] = total;
      const p = total > 0 ? (base * this.baseP[k] + extra * this.pCon) / total : this.baseP[k];
      this.keep[k] = 1 - p;
    }
  }

  /** Density multiplier s (1 + A cos(2 pi (t + 1) / 11)), t in years from 1 January 2026. */
  densityFactor(t: number): number {
    return this.densityScale * (1 + this.amplitude * Math.cos((2 * Math.PI * (t + 1)) / SOLAR_PERIOD_YR));
  }

  private densityFactorRate(t: number): number {
    const w = (2 * Math.PI) / SOLAR_PERIOD_YR;
    return -this.densityScale * this.amplitude * w * Math.sin(w * (t + 1));
  }

  /** dy/dt [objects/yr]. */
  rhs(t: number, y: Float64Array, out: Float64Array): void {
    this.setTime(t);
    const K = this.K;
    const fac = this.densityFactor(t);
    const R = this.ri.length;
    out.fill(0);
    for (let k = 0; k < K; k++) {
      const b = 3 * k;
      const eol = y[b + S] * this.invLife;
      out[b + S] += this.launchS[k] - eol;
      out[b + D] += this.launchD[k] + this.keep[k] * eol;
      for (let s = 0; s < 3; s++) {
        const flow = this.dragBase[b + s] * fac * y[b + s];
        out[b + s] -= flow;
        if (k > 0) out[b - 3 + s] += flow;
      }
      const ex = this.explosion * y[b + D];
      out[b + D] -= ex;
      out[b + N] += this.nExplosion * ex;
      for (let q = 0; q < R; q++) {
        const c = this.kappa[q * K + k] * y[b + this.ri[q]] * y[b + this.rj[q]];
        out[b] += this.change[3 * q] * c;
        out[b + 1] += this.change[3 * q + 1] * c;
        out[b + 2] += this.change[3 * q + 2] * c;
      }
    }
  }

  /** Partial derivative of the right-hand side in t (only drag depends on t). */
  rhsTime(t: number, y: Float64Array, out: Float64Array): void {
    const K = this.K;
    const dfac = this.densityFactorRate(t);
    out.fill(0);
    for (let k = 0; k < K; k++) {
      for (let s = 0; s < 3; s++) {
        const i = 3 * k + s;
        const flow = this.dragBase[i] * dfac * y[i];
        out[i] -= flow;
        if (k > 0) out[i - 3] += flow;
      }
    }
  }

  /**
   * Write the Jacobian into the dense row-major n x n array J (entries outside
   * the band are left untouched and must be zero).
   */
  jacobian(t: number, y: Float64Array, J: Float64Array): void {
    this.setTime(t);
    const K = this.K;
    const n = this.n;
    const fac = this.densityFactor(t);
    const R = this.ri.length;
    for (let k = 0; k < K; k++) {
      const b = 3 * k;
      J[(b + S) * n + b + S] -= this.invLife;
      J[(b + D) * n + b + S] += this.keep[k] * this.invLife;
      for (let s = 0; s < 3; s++) {
        const d = this.dragBase[b + s] * fac;
        J[(b + s) * n + b + s] -= d;
        if (k > 0) J[(b - 3 + s) * n + b + s] += d;
      }
      J[(b + D) * n + b + D] -= this.explosion;
      J[(b + N) * n + b + D] += this.nExplosion * this.explosion;
      for (let q = 0; q < R; q++) {
        const kap = this.kappa[q * K + k];
        const i = this.ri[q];
        const j = this.rj[q];
        const dci = kap * y[b + j];
        const dcj = kap * y[b + i];
        for (let s = 0; s < 3; s++) {
          const c = this.change[3 * q + s];
          if (c === 0) continue;
          J[(b + s) * n + b + i] += c * dci;
          J[(b + s) * n + b + j] += c * dcj;
        }
      }
    }
  }
}
