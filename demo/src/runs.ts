// Central run and drag-draw band for one setting. Used by the worker, and
// directly by the tests.

import { MODEL_DATA } from './model/data';
import { project, type Projection } from './model/projection';
import { centralDrag, dragDraws, fleetsFor, inputsFor, type Settings } from './scenario';

export interface Central {
  t: number[];
  fragments: number[];
  satellites: number[];
  derelicts: number[];
  bands: number[][];
  runaway: boolean;
  runawayTime: number | null;
  doublingTime: number;
  doublingCensored: boolean;
  /** Fragments in each shell, one row per year. */
  shells: number[][];
  /** Active satellites and derelicts in each shell, one row per year. */
  shellsSat: number[][];
  shellsDer: number[][];
}

export interface BandStats {
  done: number;
  total: number;
  /** 5th, 50th and 95th percentiles per year of total fragments. */
  fragments: [number[], number[], number[]];
  /** The same for each altitude band. */
  bands: [number[], number[], number[]][];
  runaways: number;
}

export function central(s: Settings): Central {
  const p = project(inputsFor(s, centralDrag(s.drag)), s.rule, {}, MODEL_DATA, fleetsFor(s));
  const { states, ...rest } = p;
  const K = MODEL_DATA.edges_km.length - 1;
  const per = (sp: number) => states.map((y) => Array.from({ length: K }, (_, k) => y[3 * k + sp]));
  return { ...rest, shells: per(2), shellsSat: per(0), shellsDer: per(1) };
}

export function drawRun(s: Settings, i: number): Projection {
  return project(inputsFor(s, dragDraws(s.drag)[i]), s.rule, {}, MODEL_DATA, fleetsFor(s));
}

/** Percentile with linear interpolation between order statistics (numpy's default). */
export function percentile(sorted: number[], q: number): number {
  if (sorted.length === 0) return NaN;
  const h = (sorted.length - 1) * q;
  const lo = Math.floor(h);
  const hi = Math.min(lo + 1, sorted.length - 1);
  return sorted[lo] + (h - lo) * (sorted[hi] - sorted[lo]);
}

/**
 * Yearly percentiles over the draws run so far. A draw that ran away keeps
 * its value from the year it stopped, as projection.run does in the study,
 * so the upper percentiles are then lower bounds.
 */
export function bandStats(runs: Projection[], total: number): BandStats {
  const years = MODEL_DATA.years;
  const value = (series: number[], i: number) => series[Math.min(i, series.length - 1)];
  const summarise = (pick: (p: Projection) => number[]): [number[], number[], number[]] => {
    const out: [number[], number[], number[]] = [[], [], []];
    for (let i = 0; i <= years; i++) {
      const xs = runs.map((p) => value(pick(p), i)).sort((a, b) => a - b);
      out[0].push(percentile(xs, 0.05));
      out[1].push(percentile(xs, 0.5));
      out[2].push(percentile(xs, 0.95));
    }
    return out;
  };
  return {
    done: runs.length,
    total,
    fragments: summarise((p) => p.fragments),
    bands: MODEL_DATA.bands_km.map((_, b) => summarise((p) => p.bands[b])),
    runaways: runs.filter((p) => p.runaway).length,
  };
}
