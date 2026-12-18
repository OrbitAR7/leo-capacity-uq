// Altitude against time: the spatial density of fragments in each 50 km shell
// for every year of the projection, on a logarithmic colour scale. A canvas
// holds the cells; an SVG layer holds the axes; a readout follows the pointer.

import { MODEL_DATA } from '../model/data';

const SVG = 'http://www.w3.org/2000/svg';
const R_EARTH = MODEL_DATA.constants.r_earth_km;
const EDGES = MODEL_DATA.edges_km;
const K = EDGES.length - 1;
/** Shell volumes [km³]. */
const VOL = Array.from({ length: K }, (_, k) => ((4 / 3) * Math.PI * ((R_EARTH + EDGES[k + 1]) ** 3 - (R_EARTH + EDGES[k]) ** 3)));
/** Colour scale, log10 of fragments per 10⁹ km³. */
export const LOG_MIN = -1;
export const LOG_MAX = 3;

function el<K extends keyof SVGElementTagNameMap>(name: K, attrs: Record<string, string | number> = {}) {
  const e = document.createElementNS(SVG, name);
  for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, String(v));
  return e;
}

function rgb(css: string, probe: HTMLElement): [number, number, number] {
  probe.style.color = css;
  const m = getComputedStyle(probe).color.match(/\d+(\.\d+)?/g) ?? ['0', '0', '0'];
  probe.style.color = '';
  return [Number(m[0]), Number(m[1]), Number(m[2])];
}

/** A density for reading: two significant digits, with thousands separators. */
export const fmt = (v: number) => Number(v.toPrecision(2)).toLocaleString('en-US');

/** Fragments per 10⁹ km³ in shell k. */
export const density = (count: number, k: number) => (count / VOL[k]) * 1e9;

export class HeatMap {
  private readonly canvas: HTMLCanvasElement;
  private readonly svg: SVGSVGElement;
  private readonly tip: HTMLDivElement;
  private shells: number[][] = [];
  private start = 2026;
  private years = 200;
  private geom = { left: 0, right: 0, top: 0, bottom: 0, W: 0, H: 0 };

  constructor(private readonly host: HTMLElement) {
    host.classList.add('heat-box');
    this.canvas = document.createElement('canvas');
    this.canvas.setAttribute('aria-hidden', 'true');
    this.svg = document.createElementNS(SVG, 'svg');
    this.svg.setAttribute('role', 'img');
    this.tip = document.createElement('div');
    this.tip.className = 'tip';
    this.tip.hidden = true;
    host.append(this.canvas, this.svg, this.tip);
    new ResizeObserver(() => this.draw()).observe(host);
    matchMedia('(prefers-color-scheme: dark)').addEventListener('change', () => this.draw());
    this.svg.addEventListener('pointermove', (ev) => this.onPointer(ev));
    this.svg.addEventListener('pointerleave', () => (this.tip.hidden = true));
  }

  render(shells: number[][], start: number, years: number, label: string): void {
    this.shells = shells;
    this.start = start;
    this.years = years;
    this.svg.setAttribute('aria-label', label);
    this.draw();
  }

  private draw(): void {
    if (!this.shells.length) return;
    const W = Math.max(300, this.host.clientWidth);
    const H = 300;
    const left = 58;
    const right = W - 22;
    const top = 6;
    const bottom = H - 30;
    this.geom = { left, right, top, bottom, W, H };
    this.host.style.height = `${H}px`;
    const n = Math.min(this.shells.length, this.years + 1);

    // cells
    const css = getComputedStyle(this.host);
    const c0 = rgb(css.getPropertyValue('--heat-0').trim(), this.host);
    const c1 = rgb(css.getPropertyValue('--heat-1').trim(), this.host);
    const c2 = rgb(css.getPropertyValue('--heat-2').trim(), this.host);
    const dpr = Math.min(2, window.devicePixelRatio || 1);
    this.canvas.width = Math.round(W * dpr);
    this.canvas.height = Math.round(H * dpr);
    this.canvas.style.width = `${W}px`;
    this.canvas.style.height = `${H}px`;
    const ctx = this.canvas.getContext('2d');
    if (!ctx) return;
    ctx.scale(dpr, dpr);
    const cw = (right - left) / (this.years + 1);
    const ch = (bottom - top) / K;
    for (let i = 0; i < n; i++) {
      for (let k = 0; k < K; k++) {
        const d = density(this.shells[i][k], k);
        const t = d > 0 ? Math.max(0, Math.min(1, (Math.log10(d) - LOG_MIN) / (LOG_MAX - LOG_MIN))) : 0;
        const [a, b, u] = t < 0.5 ? [c0, c1, t * 2] : [c1, c2, (t - 0.5) * 2];
        ctx.fillStyle = `rgb(${a[0] + (b[0] - a[0]) * u},${a[1] + (b[1] - a[1]) * u},${a[2] + (b[2] - a[2]) * u})`;
        ctx.fillRect(left + i * cw, bottom - (k + 1) * ch, cw + 0.5, ch + 0.5);
      }
    }

    // axes
    const svg = this.svg;
    svg.setAttribute('viewBox', `0 0 ${W} ${H}`);
    svg.setAttribute('width', String(W));
    svg.setAttribute('height', String(H));
    svg.replaceChildren();
    const g = el('g', { class: 'grid' });
    for (const alt of [200, 500, 800, 1100, 1400, 1700, 2000]) {
      const y = bottom - ((alt - EDGES[0]) / (EDGES[K] - EDGES[0])) * (bottom - top);
      const t = el('text', { x: left - 6, y: y + 4, class: 'tick', 'text-anchor': 'end' });
      t.textContent = `${alt}`;
      g.append(t);
    }
    const step = this.years > 120 ? 25 : 10;
    for (let year = Math.ceil(this.start / step) * step; year <= this.start + this.years; year += step) {
      const x = left + (year - this.start + 0.5) * cw;
      const t = el('text', { x, y: bottom + 16, class: 'tick', 'text-anchor': 'middle' });
      t.textContent = String(year);
      g.append(t);
    }
    const yt = el('text', { x: 12, y: (top + bottom) / 2, class: 'axis-title', 'text-anchor': 'middle', transform: `rotate(-90 12 ${(top + bottom) / 2})` });
    yt.textContent = 'altitude [km]';
    g.append(yt);
    svg.append(g);
  }

  private onPointer(ev: PointerEvent): void {
    const { left, right, top, bottom } = this.geom;
    const r = this.svg.getBoundingClientRect();
    const px = ev.clientX - r.left;
    const py = ev.clientY - r.top;
    if (px < left || px > right || py < top || py > bottom || !this.shells.length) {
      this.tip.hidden = true;
      return;
    }
    const i = Math.min(this.years, Math.floor(((px - left) / (right - left)) * (this.years + 1)));
    const k = Math.min(K - 1, Math.floor(((bottom - py) / (bottom - top)) * K));
    if (i >= this.shells.length) {
      this.tip.hidden = true;
      return;
    }
    const count = this.shells[i][k];
    this.tip.replaceChildren();
    const head = document.createElement('div');
    head.className = 'tip-head';
    head.textContent = `${this.start + i}, ${EDGES[k]}–${EDGES[k + 1]} km`;
    const row = document.createElement('div');
    const b = document.createElement('b');
    b.textContent = Math.round(count).toLocaleString('en-US');
    row.append(b, ` fragments, ${fmt(density(count, k))} per 10⁹ km³`);
    this.tip.append(head, row);
    this.tip.hidden = false;
    this.tip.style.left = `${Math.min(px + 14, right - 220)}px`;
    this.tip.style.top = `${Math.max(0, py - 50)}px`;
  }
}
