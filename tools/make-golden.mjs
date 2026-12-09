// How the golden fits in tests/testthat/golden were made. Kept as a record: it needs the JavaScript model
// (core/lib/*.js in the private tcg-meta repository) and won't run from this repository on its own. The
// golden JSON files are committed, so the tests don't need it.
//
// Made-up decklists (card and deck names are invented here, no real data), fitted by the JavaScript model.
// The R package must give the same lineages for the same seed.
// usage (from r-package in tcg-meta): node tools/make-golden.mjs
import { writeFileSync } from 'node:fs';
import { dpTemporal } from '../../core/lib/dptemporal.js';
import { mulberry } from '../../core/lib/dpcluster.js';

function simulate(seed, { weeks = 14, perWeek = 36, nDecks = 5, births = [[4, 'Deck F'], [8, 'Deck G']], shockWeek = null } = {}) {
  const rng = mulberry(seed), pick = a => a[Math.floor(rng() * a.length)];
  const pool = Array.from({ length: 90 }, (_, i) => `Card ${String(i + 1).padStart(3, '0')}`);
  const landPool = Array.from({ length: 12 }, (_, i) => `Land ${String(i + 1).padStart(2, '0')}`);
  const newDeck = name => {
    const main = [], side = [], lands = [];
    const used = new Set();
    const take = (p) => { let c; do c = pick(p); while (used.has(c)); used.add(c); return c; };
    for (let j = 0; j < 9; j++) main.push([take(pool), 4]);
    for (let j = 0; j < 4; j++) lands.push([take(landPool), 6]);
    for (let j = 0; j < 5; j++) side.push([take(pool), 3]);
    return { name, main, side, lands, born: 0 };
  };
  const decks = Array.from({ length: nDecks }, (_, k) => newDeck(`Deck ${'ABCDE'[k]}`));
  const lists = [], names = [], truth = [];
  const start = Date.parse('2031-11-03');
  for (let w = 0; w < weeks; w++) {
    for (const [bw, nm] of births) if (bw === w) { const d = newDeck(nm); d.born = w; decks.push(d); }
    for (const d of decks) if (rng() < 0.3) d.main[Math.floor(rng() * d.main.length)] = [pick(pool), 4];   // drift
    if (shockWeek === w) for (const d of decks) for (let j = 0; j < 3; j++) d.main[Math.floor(rng() * d.main.length)] = [pick(pool), 4];
    for (let q = 0; q < perWeek; q++) {
      const k = Math.floor(rng() * decks.length), d = decks[k];
      const cards = [];
      for (const [c, x] of d.main) cards.push({ board: 'main', name: c, qty: rng() < 0.25 ? x - 1 : x });
      for (const [c, x] of d.lands) cards.push({ board: 'main', name: c, qty: x, land: true });
      for (const [c, x] of d.side) cards.push({ board: 'side', name: c, qty: rng() < 0.3 ? x - 1 : x });
      if (rng() < 0.5) cards.push({ board: 'main', name: pick(pool), qty: 1 + Math.floor(rng() * 2) });
      if (rng() < 0.5) cards.push({ board: 'side', name: pick(pool), qty: 1 });
      const r = rng();
      // Names: mostly the deck's, some missing, a new deck unnamed in its first week, a few wrong.
      names.push(r < 0.12 || (d.born === w && w > 0) ? '' : r < 0.16 ? pick(decks).name : d.name);
      lists.push({ cards, date: new Date(start + (w * 7 + Math.floor(rng() * 7)) * 864e5).toISOString().slice(0, 10) });
      truth.push(k);
    }
  }
  return { lists, names, truth };
}

const cases = [
  { id: 'names', sim: [11, {}], opts: {} },
  { id: 'no-names', sim: [12, {}], opts: {}, noNames: true },
  { id: 'flux', sim: [13, { shockWeek: 6 }], opts: { fluxDates: ['2031-12-15'], fluxTight: 300 } },
  { id: 'holdout', sim: [14, { weeks: 10 }], opts: { seed: 7 }, holdEvery: 6 },
  { id: 'settings', sim: [15, { weeks: 10, perWeek: 24 }], opts: { seed: 3, tight: 200, halfLifeDays: 10, alpha: 1.5, beta: 0.05, sweeps: 12, labelWeight: 0.5, minLabel: 3 } },
];
for (const c of cases) {
  const { lists, names, truth } = simulate(...c.sim);
  const nm = c.noNames ? lists.map(() => '') : names;
  const holdout = c.holdEvery ? lists.map((_, i) => i % c.holdEvery === 0) : null;
  const fit = dpTemporal(lists, { names: nm, holdout, ...c.opts });
  const rows = lists.flatMap((l, i) => l.cards.map(k => [i, k.name, k.qty, k.board === 'side' ? 1 : 0, k.land ? 1 : 0]));
  writeFileSync(new URL(`../tests/testthat/golden/${c.id}.json`, import.meta.url), JSON.stringify({
    opts: c.opts, rows, date: lists.map(l => l.date), name: nm, truth, holdout,
    z: fit.z, slice: fit.slice, flux: fit.flux, heldout: fit.heldout,
  }));
  console.log(c.id, lists.length, 'lists', new Set(fit.z.filter(k => k >= 0)).size, 'clusters', 'flux', fit.flux.join(','));
}
