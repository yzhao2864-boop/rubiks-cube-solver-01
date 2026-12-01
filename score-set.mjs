// Score an output dir against sets/<seed>/keys.json using the kit checker's points().
import { readFileSync, existsSync } from 'node:fs';
import { points } from './scorer/checker/check.mjs';

const [seed, outDir] = process.argv.slice(2);
const keys = JSON.parse(readFileSync(`sets/${seed}/keys.json`, 'utf8'));
let total = 0;
const rows = [];
for (let k = 1; k <= 10; k++) {
  const id = 'i' + String(k).padStart(3, '0');
  const cube = readFileSync(`sets/${seed}/input/${id}/cube.txt`, 'utf8');
  const solPath = `${outDir}/${id}/solution.txt`;
  if (!existsSync(solPath)) { rows.push(`${id}: MISSING`); continue; }
  const sol = readFileSync(solPath, 'utf8');
  const r = points({ 'cube.txt': cube }, keys[id], { 'solution.txt': sol });
  total += r.points;
  rows.push(`${id}: ${r.detail} -> ${Math.round(r.points)}`);
}
console.log(rows.join('\n'));
console.log(`SET ${seed} SCORE ${Math.round((total * 1000) / 10)}`);
