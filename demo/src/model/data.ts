// Fixed data of the projection, exported from the Python package by
// scripts/export_demo_data.py. Nothing here is typed in by hand.
import raw from '../data/model.json';

export interface InputRange {
  name: string;
  label: string;
  low: number;
  high: number;
  scale: 'lin' | 'log';
  unit: string;
  nominal: number;
  source: string;
}

export interface ModelData {
  commit: string;
  constants: { mu_earth_m3_s2: number; r_earth_km: number; seconds_per_year: number };
  atmosphere: { base_altitude_km: number[]; nominal_density: number[]; scale_height_km: number[] };
  species: {
    mass_kg: number[];
    radius_m: number[];
    drag_free: boolean[];
    v_rel_km_s: number;
    min_fragment_length_m: number;
    explosion_scale: number;
  };
  edges_km: number[];
  bands_km: [number, number][];
  start_year: number;
  /** Initial population, shape (3, K): active satellites, derelicts, fragments. */
  x0: number[][];
  launch_S: number[];
  launch_D: number[];
  constellation_share: number[];
  constellation_launch_share: number;
  runaway_cap: number;
  years: number;
  inputs: InputRange[];
  drag_draws: {
    columns: string[];
    posterior_median: number[];
    /** Posterior correlation of log fragments per breakup with each log drag input. */
    fragment_scale_correlation: number[];
    posterior: number[][];
    ranges_nominal: number[];
    ranges: number[][];
  };
  launch_presets: { id: string; name: string; short: string; n: number; years: number; weights: number[]; source: string }[];
  inclinations: { bin_deg: number; counts: number[][][]; source: string };
  sobol: Record<string, { input: string; ST: number; low: number; high: number }[]> & { source: string };
  history: {
    catalogue: { year: number[]; debris: number[] };
    hindcast: { year: number[]; observed: number[]; p05: number[]; p50: number[]; p95: number[] };
  };
}

export const MODEL_DATA = raw as unknown as ModelData;
