// How tests/testthat/golden/split-*.json were made (10 Dec 2026). Like make-golden.mjs, a record: it needs the
// JavaScript model (core/lib/dptemporal.js in the private tcg-meta repository).
// Three decks. Deck A has two builds that share 8 of 10 main-deck cards (2 of their own each, fewer than the
// guard's 5; one build also plays a second land), and its lists carry one name. Gibbs keeps Deck A whole,
// split-merge with no guard cuts it in two, the guard keeps it whole, and a guard of sig 2 lets the split through.
// usage: node tools/make-golden-split.mjs <path to tcg-meta>
import { writeFileSync } from 'node:fs';
import { pathToFileURL } from 'node:url';
const { dpTemporal } = await import(pathToFileURL(`${process.argv[2]}/core/lib/dptemporal.js`));
const { mulberry } = await import(pathToFileURL(`${process.argv[2]}/core/lib/dpcluster.js`));

function simulate(seed, weeks = 6, perWeek = 40) {
  const rng = mulberry(seed);
  const pool = Array.from({ length: 70 }, (_, i) => `Card ${String(i + 1).padStart(3, '0')}`);
  const decks = [
    { name: 'Deck A', builds: [pool.slice(0, 10), [...pool.slice(0, 8), ...pool.slice(10, 12)]], side: pool.slice(40, 44), land: ['Land 01', 'Land 02'] },
    { name: 'Deck B', builds: [pool.slice(14, 24)], side: pool.slice(44, 48), land: ['Land 01'] },
    { name: 'Deck C', builds: [pool.slice(26, 36)], side: pool.slice(48, 52), land: ['Land 03'] },
  ];
  const lists = [], names = [], truth = [], build = [];
  const start = Date.parse('2031-11-03');
  for (let w = 0; w < weeks; w++) for (let q = 0; q < perWeek; q++) {
    const k = q % 2 === 0 ? 0 : 1 + Math.floor(rng() * 2), d = decks[k];
    const bi = Math.floor(rng() * d.builds.length);
    // Build 2 of Deck A also plays the second land, so lands alone would tell the builds apart.
    const cards = d.builds[bi].map(c => ({ board: 'main', name: c, qty: rng() < 0.2 ? 3 : 4 }));
    for (const l of (k === 0 && bi === 0 ? d.land.slice(0, 1) : d.land)) cards.push({ board: 'main', name: l, qty: 8, land: true });
    for (const c of d.side) cards.push({ board: 'side', name: c, qty: rng() < 0.3 ? 2 : 3 });
    if (rng() < 0.4) cards.push({ board: 'main', name: pool[60 + Math.floor(rng() * 10)], qty: 1 });
    lists.push({ cards, date: new Date(start + (w * 7 + Math.floor(rng() * 7)) * 864e5).toISOString().slice(0, 10) });
    names.push(rng() < 0.1 ? '' : d.name); truth.push(k); build.push(bi);
  }
  return { lists, names, truth, build };
}

const SM = { splitMerge: 20, smNear: 0.9 };
const cases = [
  { id: 'split-gibbs', opts: {} },
  { id: 'split-plain', opts: { ...SM } },
  { id: 'split-guard', opts: { ...SM, smGuard: true } },
  { id: 'split-guard-settings', opts: { ...SM, smGuard: { sig: 2, hi: 0.6, lo: 0.2 }, smScans: 3 } },
  { id: 'split-guard-anneal', opts: { ...SM, smGuard: true, anneal: 10, temp0: 4 } },
];
const { lists, names, truth, build } = simulate(17);
for (const c of cases) {
  const fit = dpTemporal(lists, { names, ...c.opts });
  const rows = lists.flatMap((l, i) => l.cards.map(k => [i, k.name, k.qty, k.board === 'side' ? 1 : 0, k.land ? 1 : 0]));
  const sm = fit.splitMerge;
  writeFileSync(new URL(`../tests/testthat/golden/${c.id}.json`, import.meta.url), JSON.stringify({
    opts: c.opts, rows, date: lists.map(l => l.date), name: names, truth, build,
    z: fit.z, slice: fit.slice, splitMerge: sm ?? null,
  }));
  const zA = new Set(fit.z.filter((k, i) => truth[i] === 0));
  console.log(c.id, lists.length, 'lists', new Set(fit.z).size, 'clusters;', zA.size, 'for Deck A;', JSON.stringify(sm));
}
