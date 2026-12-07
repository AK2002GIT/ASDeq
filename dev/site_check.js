// dev/site_check.js - ASDeq package, chat T-5d (15 Nov 2026). Tests the page code (site/asdeq_core.js) against the R results.
// The check file is written by dev/14_build_site.R (..\rebuild_check\T5d\site_check.json).
// Run:  node dev/site_check.js site ../rebuild_check/T5d/site_check.json
// It compares, for every stored row (pooled, cohort, leave-one-out, random effects), the labels and numbers that the page
// computes at the default bound with the labels and numbers stored in the package, and for 301 genes asdeq_gene() at the
// default bound and at 1.1 and 1.5 with the page lookup. Prints counts and maximum differences only. Exit code 0 = all equal.
"use strict";
const fs = require("fs"), path = require("path"), vm = require("vm");
const siteDir = process.argv[2] || "site", chkFile = process.argv[3] || path.join("..", "rebuild_check", "T5d", "site_check.json");
const ctx = { window: {}, Math, console };
ctx.globalThis = ctx.window;
vm.createContext(ctx);
for (const f of ["asdeq_data.js", "asdeq_core.js"]) vm.runInContext(fs.readFileSync(path.join(siteDir, f), "utf8"), ctx, { filename: f });
const D = ctx.window.ASDEQ_DATA, Core = ctx.window.ASDeqCore;
const CHK = JSON.parse(fs.readFileSync(chkFile, "utf8"));
const A = new Core.Atlas(D);
const arr = (x) => (x === undefined || x === null) ? [] : [].concat(x);
const nul = (x) => (x === undefined || x === null || (typeof x === "number" && isNaN(x))) ? null : x;
let fails = 0, compared = 0; const maxd = {};
function same(tag, a, b) { compared++; a = nul(a); b = nul(b); if (a !== b) { fails++; if (fails <= 20) console.log("DIFF", tag, JSON.stringify(a), JSON.stringify(b)); } }
function near(tag, a, b, tol, rel) {
  compared++; a = nul(a); b = nul(b);
  if (a === null || b === null) { if (a !== b) { fails++; if (fails <= 20) console.log("DIFF", tag, a, b); } return; }
  const d = rel ? Math.abs(a - b) / Math.max(Math.abs(b), 1e-300) : Math.abs(a - b);
  maxd[tag.split(" ")[0]] = Math.max(maxd[tag.split(" ")[0]] || 0, d);
  if (d > tol) { fails++; if (fails <= 20) console.log("DIFF", tag, a, b, d); }
}
const t0 = Date.now();
// 1. every stored row at the default bound
const cache = {};
const look = (g) => cache[g] || (cache[g] = A.lookup(D.ids[g], null));
const S = CHK.stored;
for (let i = 0; i < S.pl.g.length; i++) {
  const r = look(S.pl.g[i]), p = r.pooled, t = "pooled " + D.ids[S.pl.g[i]];
  same(t + " s", p.label_single, S.pl.s[i]); same(t + " a", p.label_atlas, S.pl.a[i]);
  same(t + " sm", p.label_single_main, S.pl.sm[i]); same(t + " am", p.label_atlas_main, S.pl.am[i]);
  near("fold " + t, p.smallest_fold, S.pl.f[i], 1e-9, true); near("b " + t, p.b_p, S.pl.b[i], 1e-12, false);
  near("se " + t, p.se_p, S.pl.se[i], 1e-12, false);
}
for (let i = 0; i < S.co.g.length; i++) {
  const c = look(S.co.g[i]).cohorts[S.co.c[i]], t = "cohort " + D.ids[S.co.g[i]] + " " + S.co.c[i];
  same(t + " s", c.label_single, S.co.s[i]); same(t + " a", c.label_atlas, S.co.a[i]);
}
for (let i = 0; i < S.loo.g.length; i++) {
  const r = look(S.loo.g[i]), om = D.cohorts[S.loo.om[i]], l = r.loo.filter((x) => x.omitted === om)[0];
  same("loo " + D.ids[S.loo.g[i]] + " " + om, l ? l.label_single : "missing", S.loo.s[i]);
}
for (let i = 0; i < S.re.g.length; i++) { const r = look(S.re.g[i]); same("re " + D.ids[S.re.g[i]], r.re ? r.re.label_single : "missing", S.re.s[i]); }
const nStored = compared;
// 2. asdeq_gene() at the default bound and at 1.1 and 1.5
for (const L of CHK.lookups) {
  const fold = nul(L.fold), r = A.lookup(L.id, fold), t = L.id + " @" + (fold || "default");
  ["s", "a", "sm", "am"].forEach((k) => {
    const js = r.cohorts.map((c) => ({ s: c.label_single, a: c.label_atlas, sm: c.label_single_main, am: c.label_atlas_main })[k]);
    arr(L.co[k]).forEach((v, i) => same("co " + t + " " + k + i, js[i], v));
  });
  arr(L.co.f).forEach((v, i) => near("cofold " + t + i, r.cohorts[i].smallest_fold, v, 1e-9, true));
  arr(L.co.q).forEach((v, i) => near("coq " + t + i, r.cohorts[i].q_tost, v, 1e-9, false));
  const p = r.pooled, P = L.pl;
  same("pl " + t + " s", p.label_single, P.s); same("pl " + t + " a", p.label_atlas, P.a);
  same("pl " + t + " sm", p.label_single_main, P.sm); same("pl " + t + " am", p.label_atlas_main, P.am); same("pl " + t + " k", p.k, P.k);
  near("plfold " + t, p.smallest_fold, P.f, 1e-9, true); near("plfoldmain " + t, p.smallest_fold_main, P.fm, 1e-9, true);
  near("plq " + t, p.q_tost, P.q, 1e-9, false); near("plqr " + t, p.q_tost_resc, P.qr, 1e-9, false);
  near("plb " + t, p.b_p, P.b, 1e-12, false); near("pllo " + t, p.lo, P.lo, 1e-12, false); near("plhi " + t, p.hi, P.hi, 1e-12, false);
  near("plp " + t, p.p, P.p, 1e-9, true); near("plQp " + t, p.Qp, P.Qp, 1e-9, true);
  const ls = arr(L.loo.s), lsm = arr(L.loo.sm);
  same("loo n " + t, r.loo.length, ls.length);
  ls.forEach((v, i) => { same("loo " + t + i, r.loo[i] && r.loo[i].label_single, v); same("loo main " + t + i, r.loo[i] && r.loo[i].label_single_main, lsm[i]); });
  const rs = arr(L.re.s), rsm = arr(L.re.sm);
  if (rs.length || r.re) { same("re " + t, r.re ? r.re.label_single : "missing", rs.length ? rs[0] : "missing"); same("re main " + t, r.re ? r.re.label_single_main : "missing", rsm.length ? rsm[0] : "missing"); }
  same("texts " + t, r.texts.join(","), arr(L.texts).join(","));
}
console.log("stored rows: " + nStored + " comparisons | lookups: " + CHK.lookups.length + " (" + (compared - nStored) + " comparisons)");
console.log("max differences: " + Object.keys(maxd).map((k) => k + " " + maxd[k].toExponential(2)).join(" | "));
console.log("time " + ((Date.now() - t0) / 1000).toFixed(1) + " s | differences: " + fails);
console.log(fails === 0 ? "PAGE CODE EQUAL TO R: yes" : "PAGE CODE EQUAL TO R: NO");
process.exit(fails === 0 ? 0 : 1);
