import { MODEL_DATA } from './model/data';
import type { BandStats, Central } from './runs';
import {
  SLIDERS,
  SLIDER_STEPS,
  defaultSettings,
  dragDraws,
  effectiveExplosionRate,
  fromPosition,
  scientific,
  toPosition,
  type DragMode,
  type Settings,
  type SliderSpec,
} from './scenario';
import { LineChart, count, type Area, type Line } from './ui/chart';
import { renderDrivers } from './ui/drivers';
import { HeatMap, density, fmt } from './ui/heatmap';
import type { Reply, Request } from './worker';

const $ = <T extends HTMLElement>(sel: string) => {
  const e = document.querySelector<T>(sel);
  if (!e) throw new Error(`missing ${sel}`);
  return e;
};

const START = MODEL_DATA.start_year;
const BAND_LABELS = MODEL_DATA.bands_km.map(([lo, hi]) => `${lo}–${hi} km`);

const state = {
  settings: defaultSettings(),
  horizon: 200,
  log: true,
  central: null as Central | null,
  band: null as BandStats | null,
  requestId: 0,
  shownId: -1,
  busy: false,
  pending: false,
};

// ------------------------------------------------------------------ controls

const sliderInputs = new Map<string, { input: HTMLInputElement; out: HTMLOutputElement; spec: SliderSpec }>();

function buildSlider(spec: SliderSpec): HTMLElement {
  const id = `in-${spec.name}`;
  const wrap = document.createElement('div');
  wrap.className = 'slider';
  const head = document.createElement('div');
  head.className = 'slider-head';
  const label = document.createElement('label');
  label.htmlFor = id;
  label.textContent = spec.title;
  const out = document.createElement('output');
  out.htmlFor.add(id);
  head.append(label, out);
  const input = document.createElement('input');
  input.type = 'range';
  input.id = id;
  input.min = '0';
  input.max = String(SLIDER_STEPS);
  input.step = '1';
  // The explanation is read out with the slider and shown on hover; the rail stays compact.
  const help = document.createElement('span');
  help.className = 'sr-only';
  help.id = `${id}-help`;
  help.textContent = spec.help;
  label.title = spec.help;
  input.setAttribute('aria-describedby', help.id);
  input.addEventListener('input', () => {
    state.settings.values[spec.name] = fromPosition(spec, Number(input.value));
    syncSlider(spec.name);
    syncUsedRate();
    schedule();
  });
  wrap.append(head, input, help);
  sliderInputs.set(spec.name, { input, out, spec });
  return wrap;
}

function syncSlider(name: string): void {
  const s = sliderInputs.get(name);
  if (!s) return;
  const v = state.settings.values[s.spec.name];
  s.input.value = String(toPosition(s.spec, v));
  const text = s.spec.format(v);
  s.out.textContent = text;
  s.input.setAttribute('aria-valuetext', text);
}

function syncControls(): void {
  for (const name of sliderInputs.keys()) syncSlider(name);
  const st = state.settings;
  document.querySelectorAll<HTMLInputElement>('input[name=rule]').forEach((r) => (r.checked = r.value === st.rule));
  document.querySelectorAll<HTMLInputElement>('input[name=drag]').forEach((r) => (r.checked = r.value === st.drag));
  $<HTMLInputElement>('#tie').checked = st.tie;
  const delta = sliderInputs.get('delta');
  if (delta) {
    delta.input.disabled = st.rule !== 'mocat3';
    delta.input.closest('.slider')?.classList.toggle('disabled', delta.input.disabled);
  }
  syncUsedRate();
}

/** The explosion rate the model receives when explosion fragments are held fixed. */
function syncUsedRate(): void {
  const st = state.settings;
  const ex = sliderInputs.get('explosion_rate');
  const box = ex?.input.closest('.slider');
  if (!box) return;
  let note = box.querySelector<HTMLElement>('.used');
  if (!note) {
    note = document.createElement('p');
    note.className = 'used';
    box.append(note);
  }
  note.hidden = !st.tie;
  note.textContent = `Used: ${scientific(effectiveExplosionRate(st))}/yr`;
}

// ---------------------------------------------------------------- launches

interface FleetSlider {
  key: 'n' | 'lo' | 'hi' | 'years';
  title: string;
  low: number;
  high: number;
  log: boolean;
  format: (v: number) => string;
}

const FLEET_SLIDERS: FleetSlider[] = [
  { key: 'n', title: 'Satellites added', low: 1000, high: 1_000_000, log: true, format: (v) => Math.round(v).toLocaleString('en-US') },
  { key: 'lo', title: 'Lowest altitude', low: 200, high: 2000, log: false, format: (v) => `${Math.round(v)} km` },
  { key: 'hi', title: 'Highest altitude', low: 200, high: 2000, log: false, format: (v) => `${Math.round(v)} km` },
  { key: 'years', title: 'Deployed over', low: 1, high: 40, log: false, format: (v) => `${Math.round(v)} yr` },
];

function initLaunches(): void {
  const sel = $<HTMLSelectElement>('#fleet-preset');
  const opts: [string, string][] = [
    ['none', '2021–2025 rate, held constant'],
    ...MODEL_DATA.launch_presets.map((p) => [p.id, `+ ${p.name}`] as [string, string]),
    ['custom', '+ Custom fleet'],
  ];
  for (const [value, text] of opts) {
    const o = document.createElement('option');
    o.value = value;
    o.textContent = text;
    sel.append(o);
  }
  const box = $('#fleet-custom');
  for (const f of FLEET_SLIDERS) {
    const id = `fleet-${f.key}`;
    const wrap = document.createElement('div');
    wrap.className = 'slider';
    const head = document.createElement('div');
    head.className = 'slider-head';
    const label = document.createElement('label');
    label.htmlFor = id;
    label.textContent = f.title;
    const out = document.createElement('output');
    out.htmlFor.add(id);
    head.append(label, out);
    const input = document.createElement('input');
    input.type = 'range';
    input.id = id;
    input.min = '0';
    input.max = '200';
    const toV = (p: number) => (f.log ? f.low * (f.high / f.low) ** (p / 200) : f.low + ((f.high - f.low) * p) / 200);
    const toP = (v: number) => Math.round(200 * (f.log ? Math.log(v / f.low) / Math.log(f.high / f.low) : (v - f.low) / (f.high - f.low)));
    const show = () => {
      const v = state.settings.fleet[f.key];
      input.value = String(toP(v));
      out.textContent = f.format(v);
      input.setAttribute('aria-valuetext', f.format(v));
    };
    input.addEventListener('input', () => {
      const fl = state.settings.fleet;
      fl[f.key] = toV(Number(input.value));
      if (f.key === 'lo' && fl.hi < fl.lo) fl.hi = fl.lo;
      if (f.key === 'hi' && fl.lo > fl.hi) fl.lo = fl.hi;
      syncFleet();
      schedule();
    });
    fleetInputs.push(show);
    wrap.append(head, input);
    box.append(wrap);
  }
  sel.addEventListener('change', () => {
    state.settings.fleet.preset = sel.value;
    syncFleet();
    schedule();
  });
  syncFleet();
}

const fleetInputs: (() => void)[] = [];

function syncFleet(): void {
  const f = state.settings.fleet;
  $<HTMLSelectElement>('#fleet-preset').value = f.preset;
  $('#fleet-custom').hidden = f.preset !== 'custom';
  const p = MODEL_DATA.launch_presets.find((x) => x.id === f.preset);
  $('#fleet-source').textContent =
    f.preset === 'none'
      ? `${Math.round(MODEL_DATA.launch_S.reduce((a, b) => a + b, 0)).toLocaleString('en-US')} payloads a year, as in the study.`
      : p
        ? `${p.short}; deployed at a steady rate, then replaced.`
        : 'Deployed at a steady rate, then replaced as they retire; spread evenly over the shells in range.';
  $('#fleet-source').title = p ? p.source : '';
  fleetInputs.forEach((show) => show());
}

function initControls(): void {
  const main = $('#sliders');
  const more = $('#sliders-more');
  for (const spec of SLIDERS) (spec.advanced ? more : main).append(buildSlider(spec));
  document.querySelectorAll<HTMLInputElement>('input[name=rule]').forEach((r) =>
    r.addEventListener('change', () => {
      state.settings.rule = r.value as Settings['rule'];
      syncControls();
      schedule();
    }),
  );
  document.querySelectorAll<HTMLInputElement>('input[name=drag]').forEach((r) =>
    r.addEventListener('change', () => {
      state.settings.drag = r.value as DragMode;
      schedule();
    }),
  );
  $<HTMLInputElement>('#tie').addEventListener('change', (e) => {
    state.settings.tie = (e.target as HTMLInputElement).checked;
    syncControls();
    schedule();
  });
  $('#reset').addEventListener('click', () => {
    state.settings = defaultSettings();
    syncFleet();
    syncControls();
    schedule();
  });
  document.querySelectorAll<HTMLInputElement>('input[name=horizon]').forEach((r) =>
    r.addEventListener('change', () => {
      state.horizon = Number(r.value);
      render();
    }),
  );
  document.querySelectorAll<HTMLInputElement>('input[name=scale]').forEach((r) =>
    r.addEventListener('change', () => {
      state.log = r.value === 'log';
      render();
    }),
  );
  syncControls();
}

// -------------------------------------------------------------------- worker

const worker = new Worker(new URL('./worker.ts', import.meta.url), { type: 'module' });

function schedule(): void {
  if (state.busy) {
    state.pending = true;
    return;
  }
  send();
}

function send(): void {
  state.busy = true;
  state.pending = false;
  state.requestId += 1;
  const req: Request = { id: state.requestId, settings: structuredClone(state.settings) };
  worker.postMessage(req);
  $('#stage').classList.add('updating');
}

worker.onmessage = (ev: MessageEvent<Reply>) => {
  const r = ev.data;
  if (r.id !== state.requestId) return;
  if (r.kind === 'central') {
    state.busy = false;
    state.central = r.result;
    state.band = null;
    state.shownId = r.id;
    $('#stage').classList.remove('updating');
    render();
    if (state.pending) send();
  } else if (r.kind === 'band') {
    state.band = r.stats;
    render();
  } else {
    state.busy = false;
    $('#summary').textContent = `The model run failed: ${r.message}`;
  }
};

// ------------------------------------------------------------------- output

const live = $('#live');
const totalChart = new LineChart($('#chart-total'), 'Fragments in LEO: catalogue history, fitted hindcast band and projection', live);
const heat = new HeatMap($('#heat'));

// ------------------------------------------------------------------ globe

type GlobeT = import('./ui/globe').Globe;
const globeState = { globe: null as GlobeT | null, year: 0, playing: 0 };
const yearInput = $<HTMLInputElement>('#globe-year');

function showGlobeYear(): void {
  const c = state.central;
  if (!c) return;
  const last = c.shells.length - 1;
  const i = Math.min(globeState.year, last);
  const sum = (a: number[]) => a.reduce((x, y) => x + y, 0);
  $('#globe-year-label').textContent = String(START + i);
  $('#g-sat').textContent = count(sum(c.shellsSat[i]));
  $('#g-der').textContent = count(sum(c.shellsDer[i]));
  $('#g-frag').textContent = count(sum(c.shells[i]));
  yearInput.setAttribute('aria-valuetext', `${START + i}`);
  const g = globeState.globe;
  if (g) {
    g.setCounts(c.shellsSat[i], c.shellsDer[i], c.shells[i]);
    $('#globe-scale').textContent = `1 dot = ${g.objectsPerDot} objects${i < globeState.year ? ` · the run stopped in ${START + i}` : ''}`;
  }
}

yearInput.addEventListener('input', () => {
  globeState.year = Number(yearInput.value);
  showGlobeYear();
});

$('#globe-play').addEventListener('click', () => {
  const btn = $('#globe-play');
  if (globeState.playing) {
    clearInterval(globeState.playing);
    globeState.playing = 0;
    btn.textContent = 'Play';
    return;
  }
  if (globeState.year >= Number(yearInput.max)) globeState.year = 0;
  btn.textContent = 'Pause';
  globeState.playing = window.setInterval(() => {
    globeState.year = Math.min(Number(yearInput.max), globeState.year + 1);
    yearInput.value = String(globeState.year);
    showGlobeYear();
    if (globeState.year >= Number(yearInput.max)) {
      clearInterval(globeState.playing);
      globeState.playing = 0;
      btn.textContent = 'Play';
    }
  }, 70);
});

new IntersectionObserver((entries) => {
  const visible = entries.some((e) => e.isIntersecting);
  if (visible && !globeState.globe) {
    void import('./ui/globe').then((m) => {
      globeState.globe = new m.Globe($('#globe'));
      showGlobeYear();
    });
  }
  globeState.globe?.setActive(visible);
}).observe($('#globe'));

/** Move focus to an input's slider, opening "More inputs" when it is there. */
function focusInput(name: string): void {
  const input = document.getElementById(`in-${name}`) as HTMLInputElement | null;
  if (!input) return;
  const more = input.closest('details');
  if (more) more.open = true;
  input.scrollIntoView({ block: 'center', behavior: 'smooth' });
  input.focus({ preventScroll: true });
}

function legend(host: HTMLElement, items: { label: string; color: string; kind: 'line' | 'area' }[]): void {
  host.replaceChildren(
    ...items.map(({ label, color, kind }) => {
      const li = document.createElement('li');
      const key = document.createElement('span');
      key.className = `key ${kind}`;
      key.style.setProperty('--c', color);
      key.setAttribute('aria-hidden', 'true');
      const text = document.createElement('span');
      text.textContent = label;
      li.append(key, text);
      return li;
    }),
  );
}

const years = (t: number[]) => t.map((x) => START + x);

function render(): void {
  const c = state.central;
  if (!c) return;
  const b = state.band;
  const hist = MODEL_DATA.history;
  const x1 = START + state.horizon;
  const projYears = years(c.t);
  const bandYears = Array.from({ length: MODEL_DATA.years + 1 }, (_, i) => START + i);
  const draws = dragDraws(state.settings.drag).length;
  const bandLabel = state.settings.drag === 'fitted' ? 'Projection, 5–95% over fitted drag' : 'Projection, 5–95% over drag ranges';

  const lines: Line[] = [
    { label: 'Catalogue', color: 'var(--ink)', x: hist.catalogue.year.map((y) => y + 1), y: hist.catalogue.debris, width: 1.75 },
    { label: 'Projection, central run', color: 'var(--series-1)', x: projYears, y: c.fragments, width: 2.25 },
  ];
  const areas: Area[] = [
    { label: 'Fitted hindcast, 90%', color: 'var(--hindcast)', x: hist.hindcast.year.map((y) => y + 1), lo: hist.hindcast.p05, hi: hist.hindcast.p95 },
  ];
  if (b) areas.push({ label: bandLabel, color: 'var(--series-1)', x: bandYears, lo: b.fragments[0], hi: b.fragments[2] });
  const markers = [{ x: START, label: 'Start of projection', className: 'start' }];
  if (c.runaway && c.runawayTime !== null) markers.push({ x: START + c.runawayTime, label: 'Runaway', className: 'runaway' });

  legend($('#legend-total'), [
    { label: 'Catalogue', color: 'var(--ink)', kind: 'line' },
    { label: 'Fitted hindcast, 90%', color: 'var(--hindcast)', kind: 'area' },
    { label: 'Projection', color: 'var(--series-1)', kind: 'line' },
    { label: b ? `5–95% over ${b.done} of ${draws} drag draws` : 'Spread over drag draws: computing', color: 'var(--series-1)', kind: 'area' },
  ]);
  totalChart.render({ x0: 1957, x1, log: state.log, lines, areas, markers, yTitle: 'Fragments', height: 340, logFloor: 1000 });

  // altitude against time
  heat.render(c.shells, START, state.horizon, 'Fragment density by altitude and year');
  const last = c.shells[Math.min(state.horizon, c.shells.length - 1)];
  let kMax = 0;
  last.forEach((v, k) => {
    if (density(v, k) > density(last[kMax], kMax)) kMax = k;
  });
  const edges = MODEL_DATA.edges_km;
  $('#heat-note').textContent =
    `Densest shell in ${START + Math.min(state.horizon, c.shells.length - 1)}: ${edges[kMax]}–${edges[kMax + 1]} km, ` +
    `${fmt(density(last[kMax], kMax))} fragments per 10⁹ km³. Central run.`;

  // drivers, from the study
  const fitted = state.settings.drag === 'fitted';
  renderDrivers($('#drivers'), fitted, state.horizon as 100 | 200, focusInput);
  $('#drivers-note').textContent =
    `Share of the variance of the fragment count after ${state.horizon} years (log scale) due to each input, ` +
    `from the study's Sobol' analysis with ${fitted ? 'the fitted' : 'the literature-range'} drag inputs. Bars: total index; line: 95% interval.` +
    (state.settings.fleet.preset === 'none' ? '' : ' The study used the 2021–2025 launch rate, without added fleets.');

  yearInput.max = String(state.horizon);
  globeState.year = Math.min(globeState.year, state.horizon);
  yearInput.value = String(globeState.year);
  showGlobeYear();

  renderFlag(c, b);
  renderSummary(c, b);
  renderTable(c, b);
  $('#status').textContent = b && b.done < b.total ? `Computing the range: ${b.done} of ${b.total} draws.` : '';
}

function at(series: number[], i: number): number {
  return i < series.length ? series[i] : NaN;
}

function renderFlag(c: Central, b: BandStats | null): void {
  const flag = $('#flag');
  const parts: string[] = [];
  if (c.runaway && c.runawayTime !== null) {
    parts.push(
      `The central run reaches ${count(MODEL_DATA.runaway_cap)} objects in ${Math.floor(START + c.runawayTime)} and stops.`,
    );
  }
  if (b && b.runaways > 0) parts.push(`${b.runaways} of ${b.done} drag draws run away within ${MODEL_DATA.years} years.`);
  flag.hidden = parts.length === 0;
  flag.replaceChildren();
  if (parts.length) {
    const title = document.createElement('strong');
    title.textContent = 'Runaway';
    const text = document.createElement('span');
    text.textContent = ` ${parts.join(' ')}`;
    flag.append(title, text);
  }
}

function renderSummary(c: Central, b: BandStats | null): void {
  const h = state.horizon;
  const range = (i: number) => (b && b.done === b.total ? ` (5–95%: ${count(b.fragments[0][i])}–${count(b.fragments[2][i])})` : '');
  const n0 = c.fragments[0];
  const parts = [`From ${count(n0)} fragments at the start of ${START}:`];
  for (const y of h === 100 ? [50, 100] : [100, 200]) {
    const v = at(c.fragments, y);
    parts.push(Number.isFinite(v) ? `${count(v)} after ${y} years${range(y)}` : `no value after ${y} years (the run stopped)`);
  }
  const dbl = c.doublingCensored
    ? `The fragment count does not double within ${MODEL_DATA.years} years.`
    : `The fragment count doubles in ${Math.round(c.doublingTime)} years.`;
  $('#summary').textContent = `${parts[0]} ${parts.slice(1).join('; ')}. ${dbl}`;

  const done = b && b.done === b.total;
  for (const y of [100, 200]) {
    const v = at(c.fragments, y);
    $(`#fig-${y}`).textContent = Number.isFinite(v) ? count(v) : 'stopped';
    $(`#fig-${y}-range`).textContent = !Number.isFinite(v)
      ? 'the run reached the runaway cap'
      : done
        ? `5–95%: ${count(b.fragments[0][y])} to ${count(b.fragments[2][y])}`
        : b
          ? `range: ${b.done} of ${b.total} draws`
          : '';
  }
  $('#fig-100-label').textContent = `Fragments in ${START + 100}`;
  $('#fig-200-label').textContent = `In ${START + 200}`;
  $('#fig-dbl').textContent = c.doublingCensored ? `> ${MODEL_DATA.years} yr` : `${Math.round(c.doublingTime)} yr`;
  $('#fig-now').textContent = `from ${count(n0)} at the start of ${START}`;
}

function renderTable(c: Central, b: BandStats | null): void {
  const table = $<HTMLTableElement>('#table');
  const caption = table.querySelector('caption');
  table.replaceChildren();
  if (caption) table.append(caption);
  const head = table.createTHead().insertRow();
  const cols = [0, 50, 100, 200];
  ['Altitude band', ...cols.map((y) => (y === 0 ? `Start of ${START}` : `After ${y} years`))].forEach((t) => {
    const th = document.createElement('th');
    th.scope = 'col';
    th.textContent = t;
    head.append(th);
  });
  const body = table.createTBody();
  const rows: [string, number[], ([number[], number[], number[]] | undefined)][] = [
    ...BAND_LABELS.map((l, i) => [l, c.bands[i], b?.bands[i]] as [string, number[], [number[], number[], number[]] | undefined]),
    ['All fragments', c.fragments, b?.fragments],
  ];
  for (const [label, series, stats] of rows) {
    const tr = body.insertRow();
    const th = document.createElement('th');
    th.scope = 'row';
    th.textContent = label;
    tr.append(th);
    for (const y of cols) {
      const td = tr.insertCell();
      const v = at(series, y);
      td.textContent = Number.isFinite(v) ? count(v) : 'stopped';
      if (y > 0 && stats && b && b.done === b.total) {
        const s = document.createElement('span');
        s.className = 'range';
        s.textContent = `${count(stats[0][y])}–${count(stats[2][y])}`;
        td.append(s);
      }
    }
  }
}

// --------------------------------------------------------------------- start

function initNotes(): void {
  const r = MODEL_DATA.drag_draws.fragment_scale_correlation;
  const max = Math.max(...r.map(Math.abs));
  $('#corr').textContent = `|r| ≤ ${max.toFixed(2)}`;
  $('#cap').textContent = count(MODEL_DATA.runaway_cap);
  $('#provenance').textContent = `Data from commit ${MODEL_DATA.commit.replace(' +uncommitted changes', '')}.`;
}

initControls();
initLaunches();
initNotes();
send();
