// How the golden fits in tests/testthat/golden were made. Kept as a record: it needs the JavaScript model
// (core/lib/*.js in the private tcg-meta repository) and won't run from this repository on its own. The
// golden JSON files are committed, so the tests don't need it.
//
// Made-up decklists (card and deck names are invented here, no real data), fitted by the JavaScript model.
// The R package must give the same lineages for the same seed.
// usage (from r-package in tcg-meta): node tools/make-golden.mjs
import { writeFileSync } from 'node:fs';
import { dpTemporal } from '../../core/lib/dptemporal.js';
import { mulberry, splitBuilds, tokenise, DP_DEFAULTS } from '../../core/lib/dpcluster.js';
import { promoteBuilds } from '../../core/lib/promote.js';
import { lineageBuilds } from '../../core/lib/buildsrcrp.js';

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

// ---- Variants (lineage_variants, promote_variants; the JavaScript calls them builds) ----------------------------
// promoteBuilds runs splitBuilds internally but returns only the new lineages, so the variants are recomputed here
// exactly as it does (same settings, tokens, lineage order and seed).
function variantsLike(decks, z, { seed = 1, split = {}, ...opts } = {}) {
  const p = { min: 40, ...opts };
  const cfg = { ...DP_DEFAULTS, lands: null, ...split };
  const { docs, V } = tokenise(decks, cfg);
  const members = new Map();
  z.forEach((k, i) => { if (k < 0) return; if (!members.has(k)) members.set(k, []); members.get(k).push(i); });
  const lineages = [...members].filter(([, m]) => m.length >= p.min).sort((a, b) => b[1].length - a[1].length || a[0] - b[0]);
  const builds = splitBuilds(docs, V, lineages.map(([, m]) => m), cfg, mulberry(seed));
  return { lineages: lineages.map(([k]) => k), builds };
}

// Lineage ids numbered as the R package numbers them: by first appearance in slice order.
function renumber(z, slice) {
  const order = z.map((_, i) => i).sort((a, b) => slice[a] - slice[b] || a - b);
  const first = [];
  for (const i of order) if (z[i] >= 0 && !first.includes(z[i])) first.push(z[i]);
  return z.map(k => (k < 0 ? -1 : first.indexOf(k) + 1));
}

// One lineage on a shared shell with two variants that each have their own cards (should be promoted), one whose
// variants differ only in copy counts (should not), and a small one (not split).
function shells(seed) {
  const rng = mulberry(seed), pick = a => a[Math.floor(rng() * a.length)];
  const pool = Array.from({ length: 90 }, (_, i) => `Card ${String(i + 1).padStart(3, '0')}`);
  const lands = ['Land 01', 'Land 02', 'Land 03', 'Land 04'];
  const shell = pool.slice(0, 9), A = pool.slice(9, 15), B = pool.slice(15, 21);
  const other = pool.slice(30, 39), extra = pool.slice(39, 45), small = pool.slice(50, 62);
  const list = (main, own, ownQty) => {
    const cards = [];
    for (const c of main) cards.push({ board: 'main', name: c, qty: rng() < 0.2 ? 3 : 4 });
    for (const c of own) cards.push({ board: 'main', name: c, qty: ownQty });
    for (const c of lands) cards.push({ board: 'main', name: c, qty: 5, land: true });
    for (let j = 0; j < 5; j++) cards.push({ board: 'side', name: pick(pool), qty: 1 + Math.floor(rng() * 3) });
    if (rng() < 0.5) cards.push({ board: 'main', name: pick(pool), qty: 1 });
    return { cards };
  };
  const decks = [], z = [];
  for (let i = 0; i < 360; i++) {
    const r = rng();
    if (r < 0.42) { decks.push(list(shell, A, 4)); z.push(1); }
    else if (r < 0.75) { decks.push(list(shell, B, 4)); z.push(1); }
    else if (r < 0.95) { decks.push(list(other, extra, rng() < 0.5 ? 4 : 1)); z.push(2); }
    else { decks.push(list(small, [], 4)); z.push(rng() < 0.3 ? -1 : 3); }
  }
  return { decks, z };
}

const variantCases = [];
{
  // The temporal fit of the "names" case, then its variants.
  const { lists, names } = simulate(11, {});
  const fit = dpTemporal(lists, { names });
  variantCases.push({ id: 'variants-names', decks: lists, z: renumber(fit.z, fit.slice), opts: { min: 20 } });
}
{
  const { decks, z } = shells(21);
  variantCases.push({ id: 'variants-shells', decks, z, opts: {} });
  variantCases.push({ id: 'variants-settings', decks, z, opts: { seed: 5, min: 30, nmin: 60, sig: 4, hi: 0.7, lo: 0.2,
    split: { splitAlpha: 1, splitTight: 30, splitInit: 3, splitSweeps: 12, minClusterSize: 8, evidence: 0.5 } } });
}
for (const c of variantCases) {
  const b = variantsLike(c.decks, c.z, c.opts);
  const pr = promoteBuilds(c.decks, c.z, { lands: null, ...c.opts });
  const rows = c.decks.flatMap((l, i) => l.cards.map(k => [i, k.name, k.qty, k.board === 'side' ? 1 : 0, k.land ? 1 : 0]));
  writeFileSync(new URL(`../tests/testthat/golden/${c.id}.json`, import.meta.url), JSON.stringify({
    opts: c.opts, rows, z: c.z, lineages: b.lineages, builds: b.builds, promoted: pr.z,
    offshoots: pr.offshoots.map(o => ({ id: o.id, parent: o.parent, n: o.n, own: o.own, parentOwn: o.parentOwn })),
  }));
  console.log(c.id, c.decks.length, 'lists', b.builds.map(x => x.length).join(','), 'variants;', pr.offshoots.length, 'promoted');
}

// ---- Temporal variants (lineage_variants(method = "temporal"); the JavaScript's rcrpBuilds) --------------------
// Same lineage selection as above; each lineage fitted by the temporal model one level down.
function temporalLike(decks, z, { seed = 1, min = 40, rcrp = {} } = {}) {
  const members = new Map();
  z.forEach((k, i) => { if (k < 0) return; if (!members.has(k)) members.set(k, []); members.get(k).push(i); });
  const lineages = [...members].filter(([, m]) => m.length >= min).sort((a, b) => b[1].length - a[1].length || a[0] - b[0]);
  const builds = lineageBuilds(decks, lineages.map(([, m]) => m), { method: 'rcrp', lands: null, seed, rcrp });
  return { lineages: lineages.map(([k]) => k), builds };
}

// A lineage of 20 four-ofs that swaps one card every 2 weeks for 30 weeks, as in core/test/buildsrcrp.test.js;
// with `two`, from week 8 about 40% of lists play a second variant (4 cards swapped). A second, smaller lineage
// with its own cards runs alongside.
function drift(seed, two) {
  const rng = mulberry(seed);
  let core = Array.from({ length: 20 }, (_, j) => `Card ${String(j).padStart(3, '0')}`), next = 100;
  const decks = [], z = [];
  for (let w = 0; w < 30; w++) {
    if (w > 0 && w % 2 === 0) { core = core.slice(); core[Math.floor(rng() * 16)] = `Card ${next++}`; }
    for (let n = 0; n < 14; n++) {
      const other = n >= 12;
      const b = !other && two && w >= 8 && rng() < 0.4;
      const names = other ? Array.from({ length: 15 }, (_, j) => `Card ${300 + j}`) : b ? [...core.slice(0, 16), 'Card 201', 'Card 202', 'Card 203', 'Card 204'] : core;
      const qty = new Map(names.map(c => [c, 3]));
      for (let m = 0; m < 2; m++) { const a = names[Math.floor(rng() * names.length)], c = names[Math.floor(rng() * names.length)]; if (qty.get(a) > 1) { qty.set(a, qty.get(a) - 1); qty.set(c, qty.get(c) + 1); } }
      const cards = [...qty].map(([name, q]) => ({ board: 'main', name, qty: q }));
      if (rng() < 0.5) cards.push({ board: 'side', name: `Card ${400 + Math.floor(rng() * 8)}`, qty: 2 });
      if (rng() < 0.7) cards.push({ board: 'main', name: 'Land 01', qty: 8, land: true });
      const date = new Date(Date.UTC(2026, 0, 5) + (7 * w + Math.floor(rng() * 7)) * 864e5).toISOString().slice(0, 10);
      decks.push({ date, cards }); z.push(other ? 2 : 1);
    }
  }
  return { decks, z };
}

const temporalCases = [];
{
  const { lists, names } = simulate(11, {});
  const fit = dpTemporal(lists, { names });
  temporalCases.push({ id: 'variants-temporal-names', decks: lists, z: renumber(fit.z, fit.slice), opts: { min: 20 } });
}
{
  const one = drift(7, false), two = drift(8, true);
  temporalCases.push({ id: 'variants-temporal-drift', decks: one.decks, z: one.z, opts: {} });
  temporalCases.push({ id: 'variants-temporal-two', decks: two.decks, z: two.z, opts: {} });
  temporalCases.push({ id: 'variants-temporal-settings', decks: two.decks, z: two.z, opts: { seed: 5, min: 30,
    rcrp: { alpha: 1, baseStrength: 20, tight: 300, splitMerge: 3, smNear: 0, smScans: 3, sweeps: 12, minSize: 8,
      evidence: 0.5, sliceDays: 5, halfLifeDays: 14, beta: 0.05, minMass: 0.1 } } });
  temporalCases.push({ id: 'variants-temporal-plain', decks: two.decks, z: two.z, opts: { seed: 2,
    rcrp: { baseStrength: 0, splitMerge: 0 } } });
}
for (const c of temporalCases) {
  const b = temporalLike(c.decks, c.z, c.opts);
  const rows = c.decks.flatMap((l, i) => l.cards.map(k => [i, k.name, k.qty, k.board === 'side' ? 1 : 0, k.land ? 1 : 0]));
  writeFileSync(new URL(`../tests/testthat/golden/${c.id}.json`, import.meta.url), JSON.stringify({
    opts: c.opts, rows, date: c.decks.map(d => d.date), z: c.z, lineages: b.lineages, builds: b.builds,
  }));
  console.log(c.id, c.decks.length, 'lists', b.builds.map(x => x.map(g => g.length).join('+')).join(' | '), 'variants');
}
