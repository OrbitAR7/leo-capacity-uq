// The LEO population on a globe (CesiumJS, offline Natural Earth imagery as in
// GNSS Explain). Each dot stands for a fixed number of objects: active
// satellites, derelicts or fragments in one 50 km shell, in the year shown.
// Dots sit on circular orbits whose inclinations are drawn from the catalogued
// inclinations of that shell and species at the end of 2025; node and phase
// are random. The motion is illustrative: dots go round at a visual rate that
// keeps the lower shells faster, as orbital speed does.

import {
  Cartesian3,
  Color,
  ImageryLayer,
  PointPrimitiveCollection,
  TileMapServiceImageryProvider,
  Viewer,
  buildModuleUrl,
  type PointPrimitive,
} from 'cesium';
import 'cesium/Build/Cesium/Widgets/widgets.css';
import { MODEL_DATA } from '../model/data';

const R_E = MODEL_DATA.constants.r_earth_km;
const EDGES = MODEL_DATA.edges_km;
const K = EDGES.length - 1;
const INCL = MODEL_DATA.inclinations;
const MAX_DOTS = 30000;
const SPECIES_COLOURS = ['#6aabf1', '#c3cad6', '#f6a04d'];

interface Dot {
  i: number;
  raan: number;
  u0: number;
  r: number; // orbit radius [m]
  w: number; // visual angular rate [rad/s]
  p: PointPrimitive;
}

/** Small deterministic generator, so a shell's dots keep their orbits as counts change. */
function mulberry(seed: number): () => number {
  let a = seed >>> 0;
  return () => {
    a = (a + 0x6d2b79f5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

/** Cumulative inclination distribution for a species and shell, with fallbacks for empty shells. */
function inclinationCdf(sp: number, k: number): number[] {
  const pick = (counts: number[]) => (counts.reduce((a, b) => a + b, 0) > 0 ? counts : null);
  const shellAll = INCL.counts[0][k].map((_, b) => INCL.counts[0][k][b] + INCL.counts[1][k][b] + INCL.counts[2][k][b]);
  const all = INCL.counts[sp][0].map((_, b) => INCL.counts[sp].reduce((a, row) => a + row[b], 0));
  const c = pick(INCL.counts[sp][k]) ?? pick(shellAll) ?? all;
  const total = c.reduce((a, b) => a + b, 0);
  let run = 0;
  return c.map((v) => (run += v) / total);
}

export class Globe {
  private readonly viewer: Viewer;
  private readonly points: PointPrimitiveCollection;
  private readonly pools: Dot[][][] = []; // [species][shell] -> dots
  private readonly rand: (() => number)[][] = [];
  private readonly cdf: number[][][] = [];
  private readonly colours = SPECIES_COLOURS.map((c) => Color.fromCssColorString(c).withAlpha(0.9));
  private readonly scratch = new Cartesian3();
  private readonly t0 = performance.now();
  private readonly still = matchMedia('(prefers-reduced-motion: reduce)').matches;
  objectsPerDot = 10;

  constructor(container: HTMLElement) {
    this.viewer = new Viewer(container, {
      baseLayer: ImageryLayer.fromProviderAsync(
        TileMapServiceImageryProvider.fromUrl(buildModuleUrl('Assets/Textures/NaturalEarthII')),
      ),
      animation: false,
      timeline: false,
      baseLayerPicker: false,
      geocoder: false,
      homeButton: false,
      sceneModePicker: false,
      navigationHelpButton: false,
      fullscreenButton: false,
      infoBox: false,
      selectionIndicator: false,
    });
    const scene = this.viewer.scene;
    scene.globe.enableLighting = false;
    scene.screenSpaceCameraController.minimumZoomDistance = 2.0e6;
    scene.screenSpaceCameraController.maximumZoomDistance = 8.0e7;
    this.viewer.camera.setView({ destination: Cartesian3.fromDegrees(45, 20, 2.2e7) });
    this.points = scene.primitives.add(new PointPrimitiveCollection());
    for (let sp = 0; sp < 3; sp++) {
      this.pools.push(Array.from({ length: K }, () => []));
      this.rand.push(Array.from({ length: K }, (_, k) => mulberry(1000 * (sp + 1) + k)));
      this.cdf.push(Array.from({ length: K }, (_, k) => inclinationCdf(sp, k)));
    }
    scene.preRender.addEventListener(() => this.move());
  }

  private newDot(sp: number, k: number): Dot {
    const u = this.rand[sp][k];
    const c = this.cdf[sp][k];
    const x = u();
    let b = 0;
    while (b < c.length - 1 && c[b] < x) b++;
    const iDeg = (b + u()) * INCL.bin_deg;
    const alt = EDGES[k] + u() * (EDGES[k + 1] - EDGES[k]);
    const r = (R_E + alt) * 1000;
    // one revolution in about 30 s at 200 km, slower higher up (rate ∝ r^-1.5)
    const w = ((2 * Math.PI) / 30) * ((R_E + 200) / (R_E + alt)) ** 1.5;
    const p = this.points.add({ position: Cartesian3.ZERO, pixelSize: sp === 2 ? 2.2 : 2.6, color: this.colours[sp], show: false });
    return { i: (iDeg * Math.PI) / 180, raan: 2 * Math.PI * u(), u0: 2 * Math.PI * u(), r, w, p };
  }

  /** Show the population of one year: counts per shell for active satellites, derelicts and fragments. */
  setCounts(sat: number[], der: number[], frag: number[]): void {
    const total = [sat, der, frag].reduce((a, s) => a + s.reduce((x, y) => x + y, 0), 0);
    this.objectsPerDot = Math.max(10, Math.ceil(total / MAX_DOTS / 10) * 10);
    [sat, der, frag].forEach((counts, sp) => {
      for (let k = 0; k < K; k++) {
        const pool = this.pools[sp][k];
        const want = Math.round(counts[k] / this.objectsPerDot);
        while (pool.length < want) pool.push(this.newDot(sp, k));
        pool.forEach((d, j) => (d.p.show = j < want));
      }
    });
    if (this.still) this.move();
  }

  private move(): void {
    const t = this.still ? 0 : (performance.now() - this.t0) / 1000;
    for (const shells of this.pools) {
      for (const pool of shells) {
        for (const d of pool) {
          if (!d.p.show) continue;
          const u = d.u0 + d.w * t;
          const cu = Math.cos(u);
          const su = Math.sin(u);
          const cO = Math.cos(d.raan);
          const sO = Math.sin(d.raan);
          const ci = Math.cos(d.i);
          this.scratch.x = d.r * (cO * cu - sO * su * ci);
          this.scratch.y = d.r * (sO * cu + cO * su * ci);
          this.scratch.z = d.r * su * Math.sin(d.i);
          d.p.position = this.scratch;
        }
      }
    }
  }

  /** Pause rendering while the globe is off screen. */
  setActive(active: boolean): void {
    this.viewer.useDefaultRenderLoop = active;
  }
}
