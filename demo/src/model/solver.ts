// Stiff integrators for the rate equations.
//
// The Python package uses scipy's Radau. Here linearly implicit Rosenbrock
// methods are used instead, with the analytic Jacobian; both are L-stable,
// which the drag terms of the lowest shells need (rates of order 10^3 per
// year against a 200-year run). The Jacobian is banded, so the
// factorisation is restricted to the band (row interchanges as in LINPACK's
// dgbfa).
//
// - integrateRos3 (used by the demo): the three-stage, order-3 method ROS3
//   of Sandu et al., "Benchmarking stiff ODE solvers for atmospheric
//   chemistry problems II: Rosenbrock solvers", Atmos. Environ. 31, 1997,
//   with an embedded order-2 error estimate; coefficients as in KPP's
//   Rosenbrock integrator.
// - integrate: the order-2 pair of MATLAB's ode23s (Shampine and Reichelt,
//   "The MATLAB ODE Suite", SIAM J. Sci. Comput. 18, 1997, Section 3), kept
//   as an independent check of the first.

export interface OdeSystem {
  n: number;
  rhs(t: number, y: Float64Array, out: Float64Array): void;
  rhsTime(t: number, y: Float64Array, out: Float64Array): void;
  jacobian(t: number, y: Float64Array, J: Float64Array): void;
}

export interface SolveOptions {
  tEnd: number;
  rtol: number;
  atol: number;
  /** Stop when the sum of the state reaches this value. */
  cap: number;
  lower: number;
  upper: number;
}

export interface Solution {
  /** Output times: every whole year up to tEnd, or up to the cap. */
  t: number[];
  y: Float64Array[];
  capped: boolean;
  /** Time at which the sum of the state reached the cap. */
  capTime: number | null;
  steps: number;
  rejected: number;
}

/** In-place banded LU with partial pivoting on a dense row-major matrix. */
export class BandLU {
  private readonly piv: Int32Array;
  constructor(
    private readonly n: number,
    private readonly kl: number,
    private readonly ku: number,
  ) {
    this.piv = new Int32Array(n);
  }

  factor(A: Float64Array): boolean {
    const { n, kl } = this;
    const width = kl + this.ku;
    for (let j = 0; j < n; j++) {
      const last = Math.min(n - 1, j + kl);
      let p = j;
      let big = Math.abs(A[j * n + j]);
      for (let i = j + 1; i <= last; i++) {
        const a = Math.abs(A[i * n + j]);
        if (a > big) {
          big = a;
          p = i;
        }
      }
      this.piv[j] = p;
      if (big === 0) return false;
      const cEnd = Math.min(n - 1, j + width);
      if (p !== j) {
        for (let c = j; c <= cEnd; c++) {
          const tmp = A[j * n + c];
          A[j * n + c] = A[p * n + c];
          A[p * n + c] = tmp;
        }
      }
      const inv = 1 / A[j * n + j];
      for (let i = j + 1; i <= last; i++) {
        const l = A[i * n + j] * inv;
        A[i * n + j] = l;
        if (l === 0) continue;
        for (let c = j + 1; c <= cEnd; c++) A[i * n + c] -= l * A[j * n + c];
      }
    }
    return true;
  }

  solve(A: Float64Array, b: Float64Array): void {
    const { n, kl } = this;
    const width = kl + this.ku;
    for (let j = 0; j < n; j++) {
      const p = this.piv[j];
      if (p !== j) {
        const tmp = b[j];
        b[j] = b[p];
        b[p] = tmp;
      }
      const last = Math.min(n - 1, j + kl);
      for (let i = j + 1; i <= last; i++) b[i] -= A[i * n + j] * b[j];
    }
    for (let i = n - 1; i >= 0; i--) {
      let s = b[i];
      const cEnd = Math.min(n - 1, i + width);
      for (let c = i + 1; c <= cEnd; c++) s -= A[i * n + c] * b[c];
      b[i] = s / A[i * n + i];
    }
  }
}

const D_GAMMA = 1 / (2 + Math.SQRT2);
const E32 = 6 + Math.SQRT2;

function sum(y: Float64Array): number {
  let s = 0;
  for (let i = 0; i < y.length; i++) s += y[i];
  return s;
}

export function integrate(sys: OdeSystem, y0: ArrayLike<number>, opt: SolveOptions): Solution {
  const n = sys.n;
  const lu = new BandLU(n, opt.lower, opt.upper);
  const J = new Float64Array(n * n);
  const W = new Float64Array(n * n);
  const F0 = new Float64Array(n);
  const F1 = new Float64Array(n);
  const F2 = new Float64Array(n);
  const T = new Float64Array(n);
  const k1 = new Float64Array(n);
  const k2 = new Float64Array(n);
  const k3 = new Float64Array(n);
  const tmp = new Float64Array(n);
  let y = Float64Array.from(y0);
  let yNew = new Float64Array(n);
  const band = opt.lower + opt.upper;

  let t = 0;
  let h = 1e-4;
  const out: Solution = { t: [0], y: [Float64Array.from(y)], capped: false, capTime: null, steps: 0, rejected: 0 };
  let nextOut = 1;
  sys.rhs(t, y, F0);
  let total = sum(y);

  while (t < opt.tEnd - 1e-12) {
    J.fill(0);
    sys.jacobian(t, y, J);
    sys.rhsTime(t, y, T);
    let hWanted = h;
    let err: number;
    for (;;) {
      h = Math.min(hWanted, nextOut - t);
      const hd = h * D_GAMMA;
      // W = I - h d J, only the band is touched.
      for (let i = 0; i < n; i++) {
        const c0 = Math.max(0, i - opt.lower);
        const c1 = Math.min(n - 1, i + band);
        for (let c = c0; c <= c1; c++) W[i * n + c] = (c === i ? 1 : 0) - hd * J[i * n + c];
      }
      if (!lu.factor(W)) throw new Error('singular iteration matrix');
      for (let i = 0; i < n; i++) k1[i] = F0[i] + hd * T[i];
      lu.solve(W, k1);
      for (let i = 0; i < n; i++) tmp[i] = y[i] + 0.5 * h * k1[i];
      sys.rhs(t + 0.5 * h, tmp, F1);
      for (let i = 0; i < n; i++) k2[i] = F1[i] - k1[i];
      lu.solve(W, k2);
      for (let i = 0; i < n; i++) {
        k2[i] += k1[i];
        yNew[i] = y[i] + h * k2[i];
      }
      sys.rhs(t + h, yNew, F2);
      for (let i = 0; i < n; i++) k3[i] = F2[i] - E32 * (k2[i] - F1[i]) - 2 * (k1[i] - F0[i]) + hd * T[i];
      lu.solve(W, k3);
      err = 0;
      for (let i = 0; i < n; i++) {
        const e = (h / 6) * Math.abs(k1[i] - 2 * k2[i] + k3[i]);
        const sc = opt.atol + opt.rtol * Math.max(Math.abs(y[i]), Math.abs(yNew[i]));
        err = Math.max(err, e / sc);
      }
      if (err <= 1) break;
      out.rejected++;
      hWanted = h * Math.max(0.2, 0.9 * err ** (-1 / 3));
      if (hWanted < 1e-12) throw new Error('step size underflow');
    }
    out.steps++;
    const tOld = t;
    t += h;
    [y, yNew] = [yNew, y];
    F0.set(F2);
    const totalNew = sum(y);
    if (totalNew >= opt.cap) {
      out.capped = true;
      out.capTime = tOld + ((opt.cap - total) / (totalNew - total)) * h;
      return out;
    }
    total = totalNew;
    if (Math.abs(t - nextOut) < 1e-9) {
      t = nextOut;
      out.t.push(t);
      out.y.push(Float64Array.from(y));
      nextOut += 1;
    }
    const grow = err === 0 ? 5 : Math.min(5, 0.9 * err ** (-1 / 3));
    // A step shortened to land on an output time does not shrink the next one.
    h = h < hWanted ? hWanted : h * grow;
  }
  return out;
}

// ROS3 coefficients (Sandu et al. 1997; KPP, Rosenbrock with Method = 2).
const R3_GAMMA = 0.435866521508459;
const R3_A21 = 1.0;
const R3_C21 = -1.0156171083877703;
const R3_C31 = 4.07599564525377;
const R3_C32 = 9.20767942983308;
const R3_ALPHA2 = 0.435866521508459;
const R3_G = [0.435866521508459, 0.24291996454816805, 2.185138002766406];
const R3_M = [1.0, 6.1697947043828245, -0.42772256543218573];
const R3_E = [0.5, -2.907955871680547, 0.2235406989781157];

export function integrateRos3(sys: OdeSystem, y0: ArrayLike<number>, opt: SolveOptions): Solution {
  const n = sys.n;
  const lu = new BandLU(n, opt.lower, opt.upper);
  const J = new Float64Array(n * n);
  const W = new Float64Array(n * n);
  const F = new Float64Array(n);
  const F2 = new Float64Array(n);
  const T = new Float64Array(n);
  const k1 = new Float64Array(n);
  const k2 = new Float64Array(n);
  const k3 = new Float64Array(n);
  const tmp = new Float64Array(n);
  let y = Float64Array.from(y0);
  let yNew = new Float64Array(n);
  const lower = opt.lower;
  const band = opt.lower + opt.upper;

  let t = 0;
  let h = 1e-4;
  const out: Solution = { t: [0], y: [Float64Array.from(y)], capped: false, capTime: null, steps: 0, rejected: 0 };
  let nextOut = 1;
  let total = sum(y);

  while (t < opt.tEnd - 1e-12) {
    for (let i = 0; i < n; i++) {
      const c0 = Math.max(0, i - lower);
      const c1 = Math.min(n - 1, i + band);
      for (let c = c0; c <= c1; c++) J[i * n + c] = 0;
    }
    sys.jacobian(t, y, J);
    sys.rhsTime(t, y, T);
    sys.rhs(t, y, F);
    let hWanted = h;
    let err: number;
    for (;;) {
      h = Math.min(hWanted, nextOut - t);
      const diag = 1 / (h * R3_GAMMA);
      for (let i = 0; i < n; i++) {
        const c0 = Math.max(0, i - lower);
        const c1 = Math.min(n - 1, i + band);
        for (let c = c0; c <= c1; c++) W[i * n + c] = (c === i ? diag : 0) - J[i * n + c];
      }
      if (!lu.factor(W)) throw new Error('singular iteration matrix');
      for (let i = 0; i < n; i++) k1[i] = F[i] + h * R3_G[0] * T[i];
      lu.solve(W, k1);
      for (let i = 0; i < n; i++) tmp[i] = y[i] + R3_A21 * k1[i];
      sys.rhs(t + R3_ALPHA2 * h, tmp, F2);
      for (let i = 0; i < n; i++) k2[i] = F2[i] + (R3_C21 / h) * k1[i] + h * R3_G[1] * T[i];
      lu.solve(W, k2);
      // Stage 3 reuses the right-hand side of stage 2 (A31 = A21, A32 = 0).
      for (let i = 0; i < n; i++) k3[i] = F2[i] + (R3_C31 / h) * k1[i] + (R3_C32 / h) * k2[i] + h * R3_G[2] * T[i];
      lu.solve(W, k3);
      err = 0;
      for (let i = 0; i < n; i++) {
        yNew[i] = y[i] + R3_M[0] * k1[i] + R3_M[1] * k2[i] + R3_M[2] * k3[i];
        const e = R3_E[0] * k1[i] + R3_E[1] * k2[i] + R3_E[2] * k3[i];
        const sc = opt.atol + opt.rtol * Math.max(Math.abs(y[i]), Math.abs(yNew[i]));
        err = Math.max(err, Math.abs(e) / sc);
      }
      if (err <= 1) break;
      out.rejected++;
      hWanted = h * Math.max(0.2, 0.9 * err ** (-1 / 3));
      if (hWanted < 1e-12) throw new Error('step size underflow');
    }
    out.steps++;
    const tOld = t;
    t += h;
    [y, yNew] = [yNew, y];
    const totalNew = sum(y);
    if (totalNew >= opt.cap) {
      out.capped = true;
      out.capTime = tOld + ((opt.cap - total) / (totalNew - total)) * h;
      return out;
    }
    total = totalNew;
    if (Math.abs(t - nextOut) < 1e-9) {
      t = nextOut;
      out.t.push(t);
      out.y.push(Float64Array.from(y));
      nextOut += 1;
    }
    const grow = err === 0 ? 6 : Math.min(6, 0.9 * err ** (-1 / 3));
    h = h < hWanted ? hWanted : h * grow;
  }
  return out;
}
