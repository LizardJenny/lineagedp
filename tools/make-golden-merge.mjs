// How tests/testthat/golden/merge-*.json were made (10 Dec 2026). Like make-golden.mjs, a record: it needs the
// JavaScript model (core/lib/dptemporal.js in the private tcg-meta repository).
// One deck whose lists carry two names ("Deck A", "Deck D", one card apart) from its first week runs as two
// parallel clusters, beside two other decks; forward-only merges join the two when the name guard is off.
// usage: node tools/make-golden-merge.mjs <path to tcg-meta>
import { writeFileSync } from 'node:fs';
import { pathToFileURL } from 'node:url';
const { dpTemporal } = await import(pathToFileURL(`${process.argv[2]}/core/lib/dptemporal.js`));
const { mulberry } = await import(pathToFileURL(`${process.argv[2]}/core/lib/dpcluster.js`));

function simulate(seed, weeks = 8, perWeek = 30) {
  const rng = mulberry(seed);
  const pool = Array.from({ length: 60 }, (_, i) => `Card ${String(i + 1).padStart(3, '0')}`);
  const decks = [
    { names: ['Deck A', 'Deck D'], main: pool.slice(0, 10), side: pool.slice(40, 44) },
    { names: ['Deck B'], main: pool.slice(12, 22), side: pool.slice(44, 48) },
    { names: ['Deck C'], main: pool.slice(24, 34), side: pool.slice(48, 52) },
  ];
  const lists = [], names = [], truth = [];
  const start = Date.parse('2031-11-03');
  for (let w = 0; w < weeks; w++) for (let q = 0; q < perWeek; q++) {
    const k = q % 2 === 0 ? 0 : 1 + Math.floor(rng() * 2), d = decks[k];
    const nm = d.names[Math.floor(rng() * d.names.length)];
    const cards = d.main.map((c, j) => ({ board: 'main', name: j === 9 && nm === 'Deck D' ? pool[11] : c, qty: rng() < 0.2 ? 3 : 4 }));
    cards.push({ board: 'main', name: 'Land 01', qty: 8, land: true });
    for (const c of d.side) cards.push({ board: 'side', name: c, qty: rng() < 0.3 ? 2 : 3 });
    if (rng() < 0.4) cards.push({ board: 'main', name: pool[54 + Math.floor(rng() * 6)], qty: 1 });
    lists.push({ cards, date: new Date(start + (w * 7 + Math.floor(rng() * 7)) * 864e5).toISOString().slice(0, 10) });
    names.push(rng() < 0.1 ? '' : nm); truth.push(k);
  }
  return { lists, names, truth };
}

const cases = [
  { id: 'merge-off', opts: { merge: true, mergeNames: null } },
  { id: 'merge-guard', opts: { merge: true } },
  { id: 'merge-overlap', opts: { merge: true, mergeNames: 0.5, mergeNamesMinLists: 5 } },
  { id: 'merge-settings', opts: { merge: true, mergeNames: null, mergeCos: 0.5, mergeEvidence: 0.35, mergeWindow: 4, mergeMinWeeks: 3, mergeMinLists: 4, mergeMargin: 1, seed: 3 } },
];
const { lists, names, truth } = simulate(31);
for (const c of cases) {
  const fit = dpTemporal(lists, { names, ...c.opts });
  const rows = lists.flatMap((l, i) => l.cards.map(k => [i, k.name, k.qty, k.board === 'side' ? 1 : 0, k.land ? 1 : 0]));
  writeFileSync(new URL(`../tests/testthat/golden/${c.id}.json`, import.meta.url), JSON.stringify({
    opts: c.opts, rows, date: lists.map(l => l.date), name: names, truth,
    z: fit.z, zMerged: fit.zMerged, slice: fit.slice, merges: fit.merges,
  }));
  console.log(c.id, lists.length, 'lists', new Set(fit.z.filter(k => k >= 0)).size, 'clusters', fit.merges.length, 'merges', new Set(fit.zMerged.filter(k => k >= 0)).size, 'after merges');
}
