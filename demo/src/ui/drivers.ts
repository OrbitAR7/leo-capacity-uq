// What drives the projection: total Sobol' indices of log10(1 + fragments) from
// the study (results/sobol_posterior.csv), as bars with their 95% intervals.
// Each bar with a slider is a button that moves focus to it.

import { MODEL_DATA } from '../model/data';

const LABELS: Record<string, string> = {
  explosion_rate: 'Explosion rate',
  disposal_constellation: 'Disposal, constellations',
  disposal_other: 'Disposal, other satellites',
  group: 'Drag and breakup inputs',
  lifetime: 'Lifetime',
  alpha_active: 'Collisions not avoided',
  alpha_active_pair: 'Not avoided, active pairs',
  solar_amplitude: 'Solar-cycle amplitude',
};

export function renderDrivers(list: HTMLElement, fitted: boolean, horizon: 100 | 200, focus: (name: string) => void): void {
  const rows = [...(MODEL_DATA.sobol[`${fitted ? 'posterior' : 'prior'}_${horizon}`] ?? [])].sort((a, b) => b.ST - a.ST);
  list.replaceChildren(
    ...rows.map((r) => {
      const li = document.createElement('li');
      const named = r.input !== 'group';
      const head = document.createElement(named ? 'button' : 'span');
      head.className = 'driver-name';
      head.textContent = LABELS[r.input] ?? r.input;
      if (named) {
        (head as HTMLButtonElement).type = 'button';
        head.title = 'Go to this input';
        head.addEventListener('click', () => focus(r.input));
      }
      const val = document.createElement('span');
      val.className = 'driver-val';
      val.textContent = r.ST < 0.005 ? '< 0.01' : r.ST.toFixed(2);
      const track = document.createElement('div');
      track.className = 'driver-track';
      track.setAttribute('aria-hidden', 'true');
      const fill = document.createElement('div');
      fill.className = 'driver-fill';
      fill.style.width = `${Math.max(0, Math.min(1, r.ST)) * 100}%`;
      const ci = document.createElement('div');
      ci.className = 'driver-ci';
      ci.style.left = `${Math.max(0, r.low) * 100}%`;
      ci.style.width = `${Math.max(0, Math.min(1, r.high) - Math.max(0, r.low)) * 100}%`;
      track.append(fill, ci);
      li.append(head, val, track);
      return li;
    }),
  );
}
