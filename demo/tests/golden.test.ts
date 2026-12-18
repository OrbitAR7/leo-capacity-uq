// The demo's model and solver, at the tolerances the page uses, against
// projections computed with the Python package (scripts/export_demo_data.py:
// scipy Radau, rtol 1e-10). Every yearly total of each species and every
// band's fragment count must agree to within a relative 1e-3, or 1 object
// for counts below 1000. The runaway flag must agree, and the runaway time
// to within a year.
import { readFileSync } from 'node:fs';
import { describe, expect, it } from 'vitest';
import { MODEL_DATA } from '../src/model/data';
import { project } from '../src/model/projection';
import { integrate, integrateRos3 } from '../src/model/solver';
import { LOWER_BANDWIDTH, SourceSink, UPPER_BANDWIDTH, type Inputs, type Rule } from '../src/model/system';

interface GoldenCase {
  name: string;
  rule: Rule;
  inputs: Inputs;
  t: number[];
  totals: number[][];
  fragments_by_band: number[][];
  fragments_by_shell_100yr: number[] | null;
  runaway: boolean;
  runaway_time: number | null;
  study_outputs: number[];
  added: string | null;
}

const golden = JSON.parse(readFileSync(new URL('./fixtures/golden.json', import.meta.url), 'utf8')) as {
  cases: GoldenCase[];
  study_outputs_names: string[];
};

const REL_TOL = 1e-3;
const close = (a: number, b: number) => Math.abs(a - b) <= Math.max(REL_TOL * Math.abs(b), 1);

function worst(a: number[], b: number[]): number {
  let w = 0;
  for (let i = 0; i < b.length; i++) w = Math.max(w, Math.abs(a[i] - b[i]) / Math.max(Math.abs(b[i]), 1000));
  return w;
}

const fleetsFor = (id: string | null) => (id ? MODEL_DATA.launch_presets.filter((p) => p.id === id) : []);

describe.each(golden.cases.map((c) => [`${c.rule}: ${c.name}`, c] as const))('%s', (_label, c) => {
  const p = project(c.inputs, c.rule, {}, MODEL_DATA, fleetsFor(c.added));

  it('flags runaway as the reference does', () => {
    expect(p.runaway).toBe(c.runaway);
    if (c.runaway) expect(Math.abs((p.runawayTime ?? NaN) - (c.runaway_time ?? NaN))).toBeLessThan(1);
  });

  it('matches yearly totals and band counts', () => {
    const n = c.t.length;
    expect(Math.abs(p.t.length - n)).toBeLessThanOrEqual(c.runaway ? 1 : 0);
    const m = Math.min(n, p.t.length);
    const series: [string, number[], number[]][] = [
      ['satellites', p.satellites, c.totals[0]],
      ['derelicts', p.derelicts, c.totals[1]],
      ['fragments', p.fragments, c.totals[2]],
      ...c.fragments_by_band.map((b, i) => [`band ${i}`, p.bands[i], b] as [string, number[], number[]]),
    ];
    for (const [name, ours, ref] of series) {
      for (let i = 0; i < m; i++) {
        if (!close(ours[i], ref[i])) {
          throw new Error(`${name} at year ${i}: ${ours[i]} against ${ref[i]}`);
        }
      }
      expect(worst(ours.slice(0, m), ref.slice(0, m))).toBeLessThan(REL_TOL);
    }
  });

  it('matches fragments per shell at 100 years', () => {
    if (!c.fragments_by_shell_100yr) return;
    const y = p.states[100];
    c.fragments_by_shell_100yr.forEach((ref, k) => expect(close(y[3 * k + 2], ref)).toBe(true));
  });

  it('gives the study outputs of projection.run', () => {
    const names = golden.study_outputs_names;
    const iDouble = names.indexOf('doubling_time_yr');
    expect(Math.abs(p.doublingTime - c.study_outputs[iDouble])).toBeLessThan(0.1);
    for (const h of [50, 100, 200]) {
      const k = Math.min(h, p.fragments.length - 1);
      const ref = c.study_outputs[names.indexOf(`log10N_total_${h}yr`)];
      expect(Math.abs(Math.log10(1 + p.fragments[k]) - ref)).toBeLessThan(5e-4);
    }
  });
});

describe('solvers', () => {
  const c = golden.cases[0];
  const errorAt = (rtol: number) => {
    const p = project(c.inputs, c.rule, { rtol, atol: rtol * 1e3 });
    return worst(p.fragments, c.totals[2]);
  };

  it('converge to the reference as the tolerance tightens', () => {
    const e = [1e-4, 1e-5, 1e-6].map(errorAt);
    expect(e[1]).toBeLessThan(e[0]);
    expect(e[2]).toBeLessThan(e[1]);
    expect(e[2]).toBeLessThan(2e-5);
  });

  it('agree with the independent order-2 method', () => {
    const sys = new SourceSink(c.inputs, c.rule);
    const y0 = new Float64Array(sys.n);
    for (let k = 0; k < sys.K; k++) for (let s = 0; s < 3; s++) y0[3 * k + s] = MODEL_DATA.x0[s][k];
    const opt = { tEnd: 200, rtol: 1e-7, atol: 1e-4, cap: 1e8, lower: LOWER_BANDWIDTH, upper: UPPER_BANDWIDTH };
    const a = integrate(sys, y0, opt);
    const b = integrateRos3(sys, y0, opt);
    for (const i of [1, 50, 100, 200]) {
      for (let j = 0; j < sys.n; j++) expect(Math.abs(a.y[i][j] - b.y[i][j])).toBeLessThan(1e-4 * Math.max(b.y[i][j], 100));
    }
  });
});
