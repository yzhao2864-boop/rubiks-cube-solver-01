// node bench.mjs <entry.ts> <dataset>...   (practice/ or generated sets/<seed>/)
// Run under the intended Node version and CPU/memory limits. Each row is one
// cold ten-cube process, including table construction. Inputs alone go to entry.
import { spawnSync } from 'node:child_process';
import { createHash } from 'node:crypto';
import { mkdtempSync, readFileSync, rmSync, lstatSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join, resolve } from 'node:path';
import { points } from './scorer/checker/check.mjs';

const [entry, ...datasets] = process.argv.slice(2);
if (!entry || !datasets.length) throw new Error('Expected entry.ts and at least one dataset');
for (const dataset of datasets) {
  const input = resolve(dataset, 'input');
  const manifest = join(dataset, 'reference/manifest.json');
  const keys = lstatSync(manifest, { throwIfNoEntry: false })?.isFile()
    ? Object.fromEntries(JSON.parse(readFileSync(manifest)).instances.map(i => [i.id, i.key]))
    : JSON.parse(readFileSync(join(dataset, 'keys.json')));
  if (Object.keys(keys).length !== 10) throw new Error('Expected ten keyed cubes');
  const out = mkdtempSync(join(tmpdir(), 'cube-bench-'));
  try {
    const start = performance.now();
    const child = spawnSync(process.execPath, [resolve(entry)], {
      env: { ...process.env, MAKEFUN_INPUT_DIR: input, MAKEFUN_OUTPUT_DIR: out },
      timeout: 60_000, encoding: 'utf8', killSignal: 'SIGKILL',
    });
    const seconds = (performance.now() - start) / 1000;
    const completed = !child.error && child.status === 0 && seconds <= 60;
    const digest = createHash('sha256');
    const rows = Object.entries(keys).sort().map(([id, key]) => {
      let score = 0, moves = null, valid = false;
      const cube = readFileSync(join(input, id, 'cube.txt'), 'utf8');
      const path = join(out, id, 'solution.txt');
      if (completed && lstatSync(join(out, id), { throwIfNoEntry: false })?.isDirectory()
          && lstatSync(path, { throwIfNoEntry: false })?.isFile() && lstatSync(path).size <= 1024) {
        const bytes = readFileSync(path);
        digest.update(id + '\0' + bytes.length + '\0').update(bytes);
        let sol;
        try { sol = new TextDecoder('utf-8', { fatal: true }).decode(bytes); } catch { /* invalid answer */ }
        if (sol !== undefined) {
          const result = points({ 'cube.txt': cube }, key, { 'solution.txt': sol });
          valid = result.valid;
          score = result.points;
          if (score > 0) moves = sol.trim() ? sol.trim().split(/\s+/).length : 0;
        }
      }
      return { id, L: key.L, moves, valid, points: score };
    });
    console.log(JSON.stringify({ dataset, node: process.version, seconds, completed,
      error: child.error?.message ?? (child.status ? child.stderr : null),
      score: Math.round(rows.reduce((s, r) => s + r.points, 0) * 100),
      solved: rows.filter(r => r.moves !== null).length, digest: digest.digest('hex'), rows }));
  } finally {
    rmSync(out, { recursive: true, force: true });
  }
}
