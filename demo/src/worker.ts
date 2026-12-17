// Runs the model off the main thread. A new request supersedes the one in
// progress: the draws are run a few at a time, and the loop stops as soon
// as a newer request has arrived.

import type { Projection } from './model/projection';
import { bandStats, central, drawRun, type BandStats, type Central } from './runs';
import { dragDraws, type Settings } from './scenario';

export type Request = { id: number; settings: Settings };
export type Reply =
  | { kind: 'central'; id: number; result: Central; ms: number }
  | { kind: 'band'; id: number; stats: BandStats }
  | { kind: 'error'; id: number; message: string };

const CHUNK = 4;
let latest = -1;

const post = (r: Reply) => (self as unknown as Worker).postMessage(r);
const yieldToMessages = () => new Promise<void>((resolve) => setTimeout(resolve, 0));

async function handle({ id, settings }: Request): Promise<void> {
  latest = id;
  try {
    const t0 = performance.now();
    const result = central(settings);
    post({ kind: 'central', id, result, ms: performance.now() - t0 });
    const n = dragDraws(settings.drag).length;
    const runs: Projection[] = [];
    for (let i = 0; i < n; i++) {
      if (i % CHUNK === 0) {
        await yieldToMessages();
        if (latest !== id) return;
      }
      runs.push(drawRun(settings, i));
      if (runs.length % (2 * CHUNK) === 0 || runs.length === n) post({ kind: 'band', id, stats: bandStats(runs, n) });
    }
  } catch (e) {
    post({ kind: 'error', id, message: e instanceof Error ? e.message : String(e) });
  }
}

self.onmessage = (ev: MessageEvent<Request>) => {
  void handle(ev.data);
};
