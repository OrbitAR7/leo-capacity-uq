// A small SVG line chart: lines, shaded ranges, vertical markers, a log or
// linear y axis, and a crosshair readout driven by pointer or keyboard.

const SVG = 'http://www.w3.org/2000/svg';

export interface Line {
  label: string;
  color: string;
  x: number[];
  y: number[];
  width?: number;
}

export interface Area {
  label: string;
  color: string;
  x: number[];
  lo: number[];
  hi: number[];
}

export interface Marker {
  x: number;
  label: string;
  className: string;
}

export interface ChartSpec {
  x0: number;
  x1: number;
  log: boolean;
  lines: Line[];
  areas: Area[];
  markers: Marker[];
  yTitle: string;
  height: number;
  /** Lowest value shown on a log axis. */
  logFloor?: number;
}

const compact = new Intl.NumberFormat('en-US', { notation: 'compact', maximumFractionDigits: 1 });
/** Object counts: exact below 10,000, three significant figures above. */
export const count = (v: number) =>
  !Number.isFinite(v)
    ? '–'
    : Math.abs(v) < 1e4
      ? Math.round(v).toLocaleString('en-US')
      : Math.round(v).toLocaleString('en-US', { maximumSignificantDigits: 3 });

function el<K extends keyof SVGElementTagNameMap>(name: K, attrs: Record<string, string | number> = {}) {
  const e = document.createElementNS(SVG, name);
  for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, String(v));
  return e;
}

function niceStep(span: number, target: number): number {
  const raw = span / target;
  const p = 10 ** Math.floor(Math.log10(raw));
  const f = raw / p;
  return (f < 1.5 ? 1 : f < 3.5 ? 2 : f < 7.5 ? 5 : 10) * p;
}

export class LineChart {
  private readonly svg: SVGSVGElement;
  private readonly tip: HTMLDivElement;
  private spec: ChartSpec | null = null;
  private cursor: number | null = null;
  private sx: (x: number) => number = (x) => x;
  private plot = { left: 0, right: 0, top: 0, bottom: 0 };

  constructor(
    private readonly host: HTMLElement,
    label: string,
    private readonly live: HTMLElement,
  ) {
    this.svg = el('svg') as SVGSVGElement;
    this.svg.setAttribute('tabindex', '0');
    this.svg.setAttribute('role', 'group');
    this.svg.setAttribute('aria-label', `${label}. Use the left and right arrow keys to read values year by year.`);
    this.tip = document.createElement('div');
    this.tip.className = 'tip';
    this.tip.hidden = true;
    host.append(this.svg, this.tip);
    new ResizeObserver(() => this.draw()).observe(host);
    this.svg.addEventListener('pointermove', (e) => this.onPointer(e));
    this.svg.addEventListener('pointerleave', () => this.setCursor(null, false));
    this.svg.addEventListener('blur', () => this.setCursor(null, false));
    this.svg.addEventListener('keydown', (e) => this.onKey(e));
  }

  render(spec: ChartSpec): void {
    this.spec = spec;
    this.draw();
  }

  private yDomain(spec: ChartSpec): [number, number] {
    let lo = Infinity;
    let hi = 0;
    const take = (x: number[], ys: number[]) => {
      x.forEach((xi, i) => {
        if (xi < spec.x0 || xi > spec.x1) return;
        const v = ys[i];
        if (!Number.isFinite(v)) return;
        if (v > 0) lo = Math.min(lo, v);
        hi = Math.max(hi, v);
      });
    };
    spec.lines.forEach((l) => take(l.x, l.y));
    spec.areas.forEach((a) => {
      take(a.x, a.hi);
      take(a.x, a.lo);
    });
    if (!(hi > 0)) return spec.log ? [1, 10] : [0, 1];
    if (spec.log) {
      const top = 10 ** Math.ceil(Math.log10(hi) + 1e-9);
      const bottom = Math.max(spec.logFloor ?? 1, 10 ** Math.floor(Math.log10(lo)));
      return [bottom, top];
    }
    const step = niceStep(hi, 5);
    return [0, Math.ceil(hi / step) * step];
  }

  private draw(): void {
    const spec = this.spec;
    if (!spec) return;
    const W = Math.max(320, this.host.clientWidth);
    const H = spec.height;
    const m = { left: 58, right: 14, top: 10, bottom: 34 };
    this.plot = { left: m.left, right: W - m.right, top: m.top, bottom: H - m.bottom };
    const { left, right, top, bottom } = this.plot;
    const [y0, y1] = this.yDomain(spec);
    const sx = (x: number) => left + ((x - spec.x0) / (spec.x1 - spec.x0)) * (right - left);
    const sy = spec.log
      ? (v: number) =>
          v > 0
            ? bottom - ((Math.log10(v) - Math.log10(y0)) / (Math.log10(y1) - Math.log10(y0))) * (bottom - top)
            : bottom + 1000 // below the plot; the clip path hides it
      : (v: number) => bottom - ((v - y0) / (y1 - y0)) * (bottom - top);
    this.sx = sx;

    const svg = this.svg;
    svg.replaceChildren();
    svg.setAttribute('viewBox', `0 0 ${W} ${H}`);
    svg.setAttribute('width', String(W));
    svg.setAttribute('height', String(H));

    // Grid and y ticks.
    const grid = el('g', { class: 'grid' });
    const yTicks: number[] = [];
    if (spec.log) {
      const decades = Math.log10(y1 / y0);
      for (let d = Math.log10(y0); d <= Math.log10(y1) + 1e-9; d++) {
        yTicks.push(10 ** d);
        if (decades <= 3 && d < Math.log10(y1) - 1e-9) yTicks.push(2 * 10 ** d, 5 * 10 ** d);
      }
    } else {
      const step = niceStep(y1 - y0, 5);
      for (let v = y0; v <= y1 + 1e-9; v += step) yTicks.push(v);
    }
    for (const v of yTicks) {
      const y = sy(v);
      grid.append(el('line', { x1: left, x2: right, y1: y, y2: y }));
      const t = el('text', { x: left - 6, y: y + 4, class: 'tick', 'text-anchor': 'end' });
      t.textContent = compact.format(v);
      grid.append(t);
    }
    const xStep = niceStep(spec.x1 - spec.x0, Math.max(3, Math.floor((right - left) / 90)));
    for (let x = Math.ceil(spec.x0 / xStep) * xStep; x <= spec.x1; x += xStep) {
      const t = el('text', { x: sx(x), y: bottom + 18, class: 'tick', 'text-anchor': 'middle' });
      t.textContent = String(x);
      grid.append(t);
      grid.append(el('line', { x1: sx(x), x2: sx(x), y1: bottom, y2: bottom + 4, class: 'axis' }));
    }
    grid.append(el('line', { x1: left, x2: right, y1: bottom, y2: bottom, class: 'axis' }));
    const yt = el('text', { x: 12, y: top + (bottom - top) / 2, class: 'axis-title', 'text-anchor': 'middle',
      transform: `rotate(-90 12 ${top + (bottom - top) / 2})` });
    yt.textContent = spec.yTitle;
    grid.append(yt);
    svg.append(grid);

    const clipId = `clip-${Math.random().toString(36).slice(2)}`;
    const clip = el('clipPath', { id: clipId });
    clip.append(el('rect', { x: left, y: top - 2, width: right - left, height: bottom - top + 4 }));
    svg.append(clip);
    const body = el('g', { 'clip-path': `url(#${clipId})` });

    for (const a of spec.areas) {
      const fwd: string[] = [];
      const back: string[] = [];
      a.x.forEach((x, i) => {
        if (!Number.isFinite(a.hi[i]) || !Number.isFinite(a.lo[i])) return;
        fwd.push(`${sx(x).toFixed(1)},${sy(a.hi[i]).toFixed(1)}`);
        back.push(`${sx(x).toFixed(1)},${sy(a.lo[i]).toFixed(1)}`);
      });
      if (fwd.length > 1) body.append(el('polygon', { points: [...fwd, ...back.reverse()].join(' '), style: `fill:${a.color}`, class: 'area' }));
    }
    for (const mk of spec.markers) {
      if (mk.x < spec.x0 || mk.x > spec.x1) continue;
      body.append(el('line', { x1: sx(mk.x), x2: sx(mk.x), y1: top, y2: bottom, class: mk.className }));
    }
    for (const l of spec.lines) {
      let d = '';
      let pen = false;
      l.x.forEach((x, i) => {
        const v = l.y[i];
        const ok = Number.isFinite(v) && (!spec.log || v > 0);
        if (!ok) {
          pen = false;
          return;
        }
        d += `${pen ? 'L' : 'M'}${sx(x).toFixed(1)},${sy(v).toFixed(1)}`;
        pen = true;
      });
      body.append(el('path', { d, style: `stroke:${l.color}`, 'stroke-width': l.width ?? 2, fill: 'none',
        'stroke-linejoin': 'round', 'stroke-linecap': 'round' }));
    }
    svg.append(body);
    for (const mk of spec.markers) {
      if (mk.x < spec.x0 || mk.x > spec.x1 || !mk.label) continue;
      const anchorEnd = sx(mk.x) > (left + right) / 2;
      const t = el('text', { x: sx(mk.x) + (anchorEnd ? -6 : 6), y: top + 14, class: `marker-label ${mk.className}`,
        'text-anchor': anchorEnd ? 'end' : 'start' });
      t.textContent = mk.label;
      svg.append(t);
    }
    svg.append(el('line', { class: 'cursor', x1: 0, x2: 0, y1: top, y2: bottom, visibility: 'hidden' }));
    this.setCursor(this.cursor, false);
  }

  private onPointer(e: PointerEvent): void {
    const spec = this.spec;
    if (!spec) return;
    const r = this.svg.getBoundingClientRect();
    const px = e.clientX - r.left;
    if (px < this.plot.left || px > this.plot.right) return this.setCursor(null, false);
    const x = spec.x0 + ((px - this.plot.left) / (this.plot.right - this.plot.left)) * (spec.x1 - spec.x0);
    this.setCursor(Math.round(x), false);
  }

  private onKey(e: KeyboardEvent): void {
    const spec = this.spec;
    if (!spec) return;
    const start = this.cursor ?? Math.round((spec.x0 + spec.x1) / 2);
    const step = e.shiftKey ? 10 : 1;
    let next: number | null = null;
    if (e.key === 'ArrowRight') next = start + step;
    else if (e.key === 'ArrowLeft') next = start - step;
    else if (e.key === 'Home') next = spec.x0;
    else if (e.key === 'End') next = spec.x1;
    else if (e.key === 'Escape') return this.setCursor(null, false);
    if (next === null) return;
    e.preventDefault();
    this.setCursor(Math.min(spec.x1, Math.max(spec.x0, next)), true);
  }

  private setCursor(x: number | null, announce: boolean): void {
    this.cursor = x;
    const line = this.svg.querySelector('line.cursor');
    const spec = this.spec;
    if (!line || !spec || x === null) {
      line?.setAttribute('visibility', 'hidden');
      this.tip.hidden = true;
      return;
    }
    const px = this.sx(x);
    line.setAttribute('x1', String(px));
    line.setAttribute('x2', String(px));
    line.setAttribute('visibility', 'visible');
    const rows: [string, string, string][] = [];
    for (const l of spec.lines) {
      const i = l.x.indexOf(x);
      if (i >= 0 && Number.isFinite(l.y[i])) rows.push([l.color, count(l.y[i]), l.label]);
    }
    for (const a of spec.areas) {
      const i = a.x.indexOf(x);
      if (i >= 0 && Number.isFinite(a.lo[i])) rows.push([a.color, `${count(a.lo[i])}–${count(a.hi[i])}`, a.label]);
    }
    const head = document.createElement('div');
    head.className = 'tip-head';
    head.textContent = `Start of ${x}`;
    this.tip.replaceChildren(head);
    for (const [color, value, label] of rows) {
      const row = document.createElement('div');
      row.className = 'tip-row';
      const key = document.createElement('span');
      key.className = 'tip-key';
      key.style.background = color;
      const b = document.createElement('b');
      b.textContent = value;
      const s = document.createElement('span');
      s.textContent = label;
      row.append(key, b, s);
      this.tip.append(row);
    }
    if (rows.length === 0) {
      const row = document.createElement('div');
      row.textContent = 'No values in this year';
      this.tip.append(row);
    }
    this.tip.hidden = false;
    const w = this.tip.offsetWidth;
    const leftPos = px + 12 + w > this.plot.right ? px - 12 - w : px + 12;
    this.tip.style.left = `${Math.max(0, leftPos)}px`;
    this.tip.style.top = `${this.plot.top + 4}px`;
    if (announce) {
      this.live.textContent = `${head.textContent}: ` + rows.map(([, v, l]) => `${l} ${v}`).join('; ');
    }
  }
}
