// Generate practice-like sets with the same scramble rules as the kit generator
// (L in 16..18, no same face twice, opposite faces only in U D / R L / F B order),
// for seeds given on the command line. Writes sets/<seed>/input/iXXX/cube.txt and
// sets/<seed>/keys.json with {L, par} per instance.
import { mkdirSync, writeFileSync } from 'node:fs';
import { Cube } from './cube.mjs';

function mulberry32(a) {
  return function () {
    a |= 0; a = (a + 0x6d2b79f5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

const args = process.argv.slice(2);
const profile = args.find(a => a.startsWith('--profile='))?.slice(10) ?? 'standard';
if (!['standard', 'all16', 'all18', 'unordered'].includes(profile)) throw new Error('Unknown scramble profile');
for (const seedArg of args.filter(a => !a.startsWith('--profile='))) {
  if (!/^\d+$/.test(seedArg)) throw new Error('Expected a numeric seed');
  const dir = `sets/${profile === 'standard' ? '' : profile + '-'}${seedArg}`;
  const rand = mulberry32(Number(seedArg));
  const int = (lo, hi) => lo + Math.floor(rand() * (hi - lo + 1));
  const keys = {};
  for (let k = 1; k <= 10; k++) {
    const id = 'i' + String(k).padStart(3, '0');
    for (;;) {
      const L = profile === 'all16' ? 16 : profile === 'all18' ? 18 : int(16, 18);
      const moves = [];
      let last = -1;
      while (moves.length < L) {
        const m = int(0, 17);
        const face = (m / 3) | 0;
        if (last !== -1 && (face === last || (profile !== 'unordered' && face === last - 3))) continue;
        moves.push(m); last = face;
      }
      const cube = new Cube().apply(moves);
      if (cube.isSolved()) continue;
      mkdirSync(`${dir}/input/${id}`, { recursive: true });
      writeFileSync(`${dir}/input/${id}/cube.txt`, cube.toFacelets() + '\n');
      keys[id] = { L, par: L - 2 };
      break;
    }
  }
  writeFileSync(`${dir}/keys.json`, JSON.stringify(keys, null, 2));
  console.log('generated', dir);
}
