import { describe, expect, it } from 'vitest';
import { MODEL_DATA } from '../src/model/data';
import { explosionFragments } from '../src/model/physics';
import { bandMembers } from '../src/model/projection';
import { SourceSink, type Inputs } from '../src/model/system';

const nominal = Object.fromEntries(MODEL_DATA.inputs.map((i) => [i.name, i.nominal])) as unknown as Inputs;

describe('model pieces', () => {
  it('gives 238.9 explosion fragments of at least 10 cm, as priors.py states', () => {
    expect(explosionFragments(1, 0.1)).toBeCloseTo(238.9, 1);
  });

  it('puts every shell in exactly one altitude band', () => {
    const all = bandMembers().flat().sort((a, b) => a - b);
    expect(all).toEqual(Array.from({ length: MODEL_DATA.edges_km.length - 1 }, (_, k) => k));
  });

  it.each(['breakup_model', 'mocat3'] as const)('has an analytic Jacobian that matches finite differences (%s)', (rule) => {
    const sys = new SourceSink(nominal, rule);
    const n = sys.n;
    const y = new Float64Array(n);
    for (let k = 0; k < sys.K; k++) for (let s = 0; s < 3; s++) y[3 * k + s] = MODEL_DATA.x0[s][k] + 10 * (s + 1);
    const t = 3.7;
    const J = new Float64Array(n * n);
    sys.jacobian(t, y, J);
    const f0 = new Float64Array(n);
    const f1 = new Float64Array(n);
    for (let j = 0; j < n; j++) {
      const h = 1e-6 * Math.max(1, Math.abs(y[j]));
      const yp = Float64Array.from(y);
      yp[j] += h;
      const ym = Float64Array.from(y);
      ym[j] -= h;
      sys.rhs(t, yp, f1);
      sys.rhs(t, ym, f0);
      for (let i = 0; i < n; i++) {
        const fd = (f1[i] - f0[i]) / (2 * h);
        expect(Math.abs(fd - J[i * n + j])).toBeLessThan(1e-6 * Math.max(1, Math.abs(fd)));
        // Entries outside the band must be zero.
        if (i - j > 2 || j - i > 3) expect(J[i * n + j]).toBe(0);
      }
    }
  });

  it('has a time derivative that matches finite differences', () => {
    const sys = new SourceSink(nominal, 'breakup_model');
    const y = new Float64Array(sys.n);
    for (let k = 0; k < sys.K; k++) for (let s = 0; s < 3; s++) y[3 * k + s] = MODEL_DATA.x0[s][k];
    const T = new Float64Array(sys.n);
    const a = new Float64Array(sys.n);
    const b = new Float64Array(sys.n);
    sys.rhsTime(2.2, y, T);
    sys.rhs(2.2 + 1e-6, y, a);
    sys.rhs(2.2 - 1e-6, y, b);
    for (let i = 0; i < sys.n; i++) expect(Math.abs((a[i] - b[i]) / 2e-6 - T[i])).toBeLessThan(1e-4 * Math.max(1, Math.abs(T[i])));
  });
});
