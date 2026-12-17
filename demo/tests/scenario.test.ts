import { describe, expect, it } from 'vitest';
import { MODEL_DATA } from '../src/model/data';
import { bandStats, central, percentile } from '../src/runs';
import { SLIDERS, SLIDER_STEPS, defaultSettings, fromPosition, inputsFor, toPosition } from '../src/scenario';
import { project } from '../src/model/projection';

describe('controls', () => {
  it('span exactly the ranges of priors.py', () => {
    for (const s of SLIDERS) {
      const r = MODEL_DATA.inputs.find((i) => i.name === s.name)!;
      expect(fromPosition(s, 0)).toBeCloseTo(r.low, 12);
      expect(fromPosition(s, SLIDER_STEPS)).toBeCloseTo(r.high, 12);
      expect(toPosition(s, r.nominal)).toBe(SLIDER_STEPS / 2);
    }
  });

  it('start at the range midpoints', () => {
    const s = defaultSettings();
    for (const spec of SLIDERS) expect(s.values[spec.name]).toBe(spec.range.nominal);
  });

  it('hold catalogued explosion fragments fixed by dividing the rate by fragments per breakup', () => {
    const s = defaultSettings();
    s.values.fragment_scale = 2;
    expect(inputsFor(s, [0.1, 0.01, 1]).explosion_rate).toBeCloseTo(s.values.explosion_rate / 2, 15);
    s.tie = false;
    expect(inputsFor(s, [0.1, 0.01, 1]).explosion_rate).toBe(s.values.explosion_rate);
  });
});

describe('band statistics', () => {
  it('interpolate percentiles as numpy does', () => {
    expect(percentile([1, 2, 3, 4], 0.05)).toBeCloseTo(1.15, 12);
    expect(percentile([1, 2, 3, 4], 0.5)).toBe(2.5);
    expect(percentile([7], 0.95)).toBe(7);
  });

  it('hold a stopped draw at its last value', () => {
    const p = project(inputsFor(defaultSettings(), MODEL_DATA.drag_draws.posterior_median), 'breakup_model', { years: 10 });
    const short = { ...p, fragments: p.fragments.slice(0, 5), bands: p.bands.map((b) => b.slice(0, 5)) };
    const st = bandStats([short], 1);
    expect(st.fragments[2][MODEL_DATA.years]).toBe(p.fragments[4]);
  });

  it('give a central run that starts from the catalogued population', () => {
    const c = central(defaultSettings());
    const x0 = MODEL_DATA.x0[2].reduce((a, b) => a + b, 0);
    expect(c.fragments[0]).toBe(x0);
    expect(c.t.length).toBe(MODEL_DATA.years + 1);
  });
});
