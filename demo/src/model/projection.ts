// One projection from the catalogued end-2025 population with launches held
// at the 2021-2025 rate, as projection.run in the Python package.

import { MODEL_DATA, type ModelData } from './data';
import { D, N, S } from './physics';
import { integrateRos3 } from './solver';
import { LOWER_BANDWIDTH, SourceSink, UPPER_BANDWIDTH, type AddedFleet, type Inputs, type Rule } from './system';

// Tolerances of every run the demo shows. With these the largest difference
// from the reference runs in tests/fixtures/golden.json is below 1e-4.
export const SOLVER_RTOL = 1e-5;
export const SOLVER_ATOL = 1e-2;

export interface Projection {
  /** Years from the start of 2026. */
  t: number[];
  /** Totals over all shells: active satellites, derelicts, fragments; one value per year. */
  satellites: number[];
  derelicts: number[];
  fragments: number[];
  /** Fragments in each altitude band of data.bands_km, one series per band. */
  bands: number[][];
  runaway: boolean;
  /** Years from the start of 2026 at which the total reached the runaway cap. */
  runawayTime: number | null;
  /** Years for the fragment count to double; equal to the run length when it does not. */
  doublingTime: number;
  doublingCensored: boolean;
  /** Full state each year, ordered shell by shell (index 3k + species). */
  states: Float64Array[];
}

export function bandMembers(data: ModelData = MODEL_DATA): number[][] {
  const e = data.edges_km;
  return data.bands_km.map(([lo, hi]) => {
    const ks: number[] = [];
    for (let k = 0; k + 1 < e.length; k++) {
      const c = 0.5 * (e[k] + e[k + 1]);
      if (c >= lo && c < hi) ks.push(k);
    }
    return ks;
  });
}

export function project(
  v: Inputs,
  rule: Rule,
  opts: { rtol?: number; atol?: number; years?: number } = {},
  data: ModelData = MODEL_DATA,
  fleets: AddedFleet[] = [],
): Projection {
  const sys = new SourceSink(v, rule, data, fleets);
  const K = sys.K;
  const y0 = new Float64Array(3 * K);
  for (let k = 0; k < K; k++) for (let s = 0; s < 3; s++) y0[3 * k + s] = data.x0[s][k];
  const sol = integrateRos3(sys, y0, {
    tEnd: opts.years ?? data.years,
    rtol: opts.rtol ?? SOLVER_RTOL,
    atol: opts.atol ?? SOLVER_ATOL,
    cap: data.runaway_cap,
    lower: LOWER_BANDWIDTH,
    upper: UPPER_BANDWIDTH,
  });
  const members = bandMembers(data);
  const total = (y: Float64Array, s: number) => {
    let a = 0;
    for (let k = 0; k < K; k++) a += y[3 * k + s];
    return a;
  };
  const fragments = sol.y.map((y) => total(y, N));
  const target = 2 * fragments[0];
  const j = fragments.findIndex((x) => x >= target);
  let doublingTime = opts.years ?? data.years;
  if (j > 0) {
    const a = fragments[j - 1];
    const b = fragments[j];
    doublingTime = sol.t[j - 1] + ((target - a) / (b - a)) * (sol.t[j] - sol.t[j - 1]);
  } else if (j === 0) {
    doublingTime = 0;
  }
  return {
    t: sol.t,
    satellites: sol.y.map((y) => total(y, S)),
    derelicts: sol.y.map((y) => total(y, D)),
    fragments,
    bands: members.map((ks) => sol.y.map((y) => ks.reduce((a, k) => a + y[3 * k + N], 0))),
    runaway: sol.capped,
    runawayTime: sol.capTime,
    doublingTime,
    doublingCensored: j < 0,
    states: sol.y,
  };
}
