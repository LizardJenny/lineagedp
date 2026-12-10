// How tests/testthat/golden/group-*.json were made (10 Dec 2026). Like make-golden.mjs, a record: it needs the
// JavaScript model (core/lib/dptemporal.js in the private tcg-meta repository, with `groupStart`).
// Three decks from the start; two new decks are born in later weeks and carry their names from their first week,
// so placing a week's same-named lists as a group (groupStart, the default) opens a lineage for each at once,
// while placing lists one at a time (groupStart: false) may not.
// usage: node tools/make-golden-group.mjs <path to tcg-meta>
import { writeFileSync } from 'node:fs';
import { pathToFileURL } from 'node:url';
const { dpTemporal } = await import(pathToFileURL(`${process.argv[2]}/core/lib/dptemporal.js`));
const { mulberry } = await import(pathToFileURL(`${process.argv[2]}/core/lib/dpcluster.js`));

function simulate(seed, weeks = 9, perWeek = 30) {
  const rng = mulberry(seed);
  const pool = Array.from({ length: 80 }, (_, i) => `Card ${String(i + 1).padStart(3, '0')}`);
  // A new deck shares 7 of its 10 main-deck cards with an older one, so a single list of it fits the older cluster.
  const decks = [
    { name: 'Deck A', main: pool.slice(0, 10), side: pool.slice(60, 64), born: 0 },
    { name: 'Deck B', main: pool.slice(12, 22), side: pool.slice(64, 68), born: 0 },
    { name: 'Deck C', main: pool.slice(24, 34), side: pool.slice(68, 72), born: 0 },
    { name: 'Deck F', main: [...pool.slice(0, 7), ...pool.slice(36, 39)], side: pool.slice(60, 64), born: 3 },
    { name: 'Deck G', main: [...pool.slice(12, 19), ...pool.slice(44, 47)], side: pool.slice(64, 68), born: 6 },
  ];
  const lists = [], names = [], truth = [];
  const start = Date.parse('2031-11-03');
  for (let w = 0; w < weeks; w++) {
    const live = decks.map((d, k) => [d, k]).filter(([d]) => d.born <= w);
    for (let q = 0; q < perWeek; q++) {
      const [d, k] = live[Math.floor(rng() * live.length)];
      const cards = d.main.map(c => ({ board: 'main', name: c, qty: rng() < 0.2 ? 3 : 4 }));
      cards.push({ board: 'main', name: 'Land 01', qty: 8, land: true });
      for (const c of d.side) cards.push({ board: 'side', name: c, qty: rng() < 0.3 ? 2 : 3 });
      if (rng() < 0.4) cards.push({ board: 'main', name: pool[74 + Math.floor(rng() * 6)], qty: 1 });
      lists.push({ cards, date: new Date(start + (w * 7 + Math.floor(rng() * 7)) * 864e5).toISOString().slice(0, 10) });
      names.push(rng() < 0.1 ? '' : d.name); truth.push(k);
    }
  }
  return { lists, names, truth };
}

const cases = [
  { id: 'group-on', sim: 41, opts: {} },
  { id: 'group-off', sim: 41, opts: { groupStart: false } },
  { id: 'group-off-settings', sim: 42, opts: { groupStart: false, minLabel: 3, seed: 3, labelWeight: 0.5 } },
];
for (const c of cases) {
  const { lists, names, truth } = simulate(c.sim);
  const fit = dpTemporal(lists, { names, ...c.opts });
  const rows = lists.flatMap((l, i) => l.cards.map(k => [i, k.name, k.qty, k.board === 'side' ? 1 : 0, k.land ? 1 : 0]));
  writeFileSync(new URL(`../tests/testthat/golden/${c.id}.json`, import.meta.url), JSON.stringify({
    opts: c.opts, rows, date: lists.map(l => l.date), name: names, truth, z: fit.z, slice: fit.slice,
  }));
  const born = [3, 4].map(k => { const zs = fit.z.filter((_, i) => truth[i] === k); const top = Math.max(...[...new Set(zs)].map(v => zs.filter(x => x === v).length)); return `${k}:${top}/${zs.length}`; });
  console.log(c.id, lists.length, 'lists', new Set(fit.z.filter(k => k >= 0)).size, 'clusters; new decks (largest cluster share):', born.join(' '));
}
