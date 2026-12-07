// ASDeq one-gene page: the rules of the R package (R/labels.R, R/fallback.R, R/gene.R), written again for the browser.
// No page layout here; index.html draws the result. Tested against the R results by dev/site_check.js.
(function (root) {
  "use strict";
  var SQRTPI = Math.sqrt(Math.PI);

  // erfc with full double precision: series of erf below 3, continued fraction above (no library)
  function erfc(x) {
    if (x < 0) return 2 - erfc(-x);
    if (x < 3) {
      var x2 = x * x, term = x, sum = x, n = 0;
      while (Math.abs(term) > 1e-17 * Math.abs(sum)) { n += 1; term *= 2 * x2 / (2 * n + 1); sum += term; }
      return 1 - 2 / SQRTPI * Math.exp(-x2) * sum;
    }
    var f = x;
    for (var k = 120; k >= 1; k--) f = x + (k / 2) / f;
    return Math.exp(-x * x) / (SQRTPI * f);
  }
  function pnorm(z) { return 0.5 * erfc(-z / Math.SQRT2); }
  // upper tail of chi-square with df 1 or 2 (heterogeneity P; k is at most 3)
  function pchisqUpper(q, df) { return df === 1 ? erfc(Math.sqrt(q / 2)) : (df === 2 ? Math.exp(-q / 2) : NaN); }

  // p.adjust(p, "BH") of R
  function bh(p) {
    var n = p.length, o = new Array(n), q = new Array(n), i;
    for (i = 0; i < n; i++) o[i] = i;
    o.sort(function (a, b) { return p[b] - p[a] || a - b; });
    var cm = Infinity;
    for (i = 0; i < n; i++) { var v = p[o[i]] * n / (n - i); if (v < cm) cm = v; q[o[i]] = Math.min(1, cm); }
    return q;
  }
  function tost(b, se, B) { return Math.max(pnorm((b - B) / se), 1 - pnorm((b + B) / se)); }
  function inside(lo, hi, B) { return lo !== null && hi !== null && !isNaN(lo) && !isNaN(hi) && lo > -B && hi < B; }
  function labSingle(ch, lo, hi, B) { return ch ? "Changed" : (inside(lo, hi, B) ? "Equivalent" : "Inconclusive"); }
  function labAtlas(ch, q, alpha) { return ch ? "Changed" : (q < alpha ? "Equivalent" : "Inconclusive"); }
  function fbLabel(main, eqResc, has28) { return (has28 && main === "Equivalent" && eqResc !== true) ? "Inconclusive" : main; }

  function Atlas(D) {
    var M = D.meta, z = M.z90, c0 = M.c0, CN = D.cohorts, A28 = CN.indexOf("GSE28521_B");
    this.D = D; this.M = M; this.CN = CN; this.A28 = A28;
    var nG = D.ids.length, i;
    this.idIndex = {}; this.symIndex = {}; this.symUpper = {};
    for (i = 0; i < nG; i++) {
      this.idIndex[D.ids[i]] = i;
      var s = D.sym[i];
      if (s) { (this.symIndex[s] = this.symIndex[s] || []).push(i); var u = s.toUpperCase(); (this.symUpper[u] = this.symUpper[u] || []).push(i); }
    }
    // cohort rows by gene
    var C = D.co, nC = C.g.length;
    this.coByGene = {};
    for (i = 0; i < nC; i++) (this.coByGene[C.g[i]] = this.coByGene[C.g[i]] || []).push(i);
    this.coResc = { b: new Array(nC), se: new Array(nC) };
    for (i = 0; i < nC; i++) {
      var r = C.c[i] === A28;
      this.coResc.b[i] = r ? C.b[i] / c0 : C.b[i];
      this.coResc.se[i] = r ? C.se[i] / c0 : C.se[i];
    }
    // pooled rows (fixed effect, rule 3.4), main and with the array rescaled
    var P = D.pl, nP = P.g.length;
    this.plByGene = {}; this.pool = [];
    for (i = 0; i < nP; i++) {
      var rows = this.coByGene[P.g[i]] || [];
      var sw = 0, swb = 0, swr = 0, swbr = 0, h28 = false, cohorts = [];
      rows.sort(function (a, b) { return C.c[a] - C.c[b]; });
      for (var j = 0; j < rows.length; j++) {
        var x = rows[j], w = 1 / (C.se[x] * C.se[x]), wr = 1 / (this.coResc.se[x] * this.coResc.se[x]);
        sw += w; swb += w * C.b[x]; swr += wr; swbr += wr * this.coResc.b[x];
        if (C.c[x] === A28) h28 = true;
        cohorts.push(CN[C.c[x]]);
      }
      var bp = swb / sw, sp = Math.sqrt(1 / sw), Q = 0;
      for (j = 0; j < rows.length; j++) { var y = rows[j]; Q += (C.b[y] - bp) * (C.b[y] - bp) / (C.se[y] * C.se[y]); }
      var br = swbr / swr, sr = Math.sqrt(1 / swr), k = rows.length;
      this.pool.push({ g: P.g[i], k: k, rows: rows, cohorts: cohorts.join("+"), b: bp, se: sp, lo: bp - z * sp, hi: bp + z * sp,
        p: 2 * pnorm(-Math.abs(bp / sp)), Q: Q, Qp: k > 1 ? pchisqUpper(Q, k - 1) : null, ch: P.ch[i] === 1, has28: h28,
        br: br, sr: sr, lor: br - z * sr, hir: br + z * sr });
      this.plByGene[P.g[i]] = i;
    }
    this.looByGene = {}; for (i = 0; i < D.loo.g.length; i++) (this.looByGene[D.loo.g[i]] = this.looByGene[D.loo.g[i]] || []).push(i);
    this.reByGene = {}; for (i = 0; i < D.re.g.length; i++) this.reByGene[D.re.g[i]] = i;
    this.qCache = {};
    // sorted symbols for suggestions
    this.symSorted = Object.keys(this.symUpper).sort();
  }

  // atlas-wide q at one bound: per cohort, pooled k >= 2, and the rescaled ones (A12.3, A13.10)
  Atlas.prototype.q = function (B) {
    var key = B.toPrecision(15);
    if (this.qCache[key]) return this.qCache[key];
    var C = this.D.co, nC = C.g.length, i, k, out = { co: new Array(nC), coR: new Array(nC), pl: new Array(this.pool.length), plR: new Array(this.pool.length) };
    for (k = 0; k < this.CN.length; k++) {
      var idx = [], p = [], pr = [];
      for (i = 0; i < nC; i++) if (C.c[i] === k) { idx.push(i); p.push(tost(C.b[i], C.se[i], B)); if (k === this.A28) pr.push(tost(this.coResc.b[i], this.coResc.se[i], B)); }
      var q = bh(p); for (i = 0; i < idx.length; i++) out.co[idx[i]] = q[i];
      if (k === this.A28) { var qr = bh(pr); for (i = 0; i < idx.length; i++) out.coR[idx[i]] = qr[i]; }
    }
    var i2 = [], pp = [], ppr = [];
    for (i = 0; i < this.pool.length; i++) if (this.pool[i].k >= 2) { i2.push(i); pp.push(tost(this.pool[i].b, this.pool[i].se, B)); ppr.push(tost(this.pool[i].br, this.pool[i].sr, B)); }
    var qp = bh(pp), qpr = bh(ppr);
    for (i = 0; i < i2.length; i++) { out.pl[i2[i]] = qp[i]; out.plR[i2[i]] = qpr[i]; }
    this.qCache[key] = out;
    return out;
  };

  // rule 1.2: an Ensembl ID (version allowed), or a symbol that matches exactly one GENCODE v40 gene
  Atlas.prototype.match = function (query) {
    var g = String(query || "").trim();
    if (!g) return { error: "Type one gene symbol or one Ensembl gene ID." };
    if (/^ENSG[0-9]{11}(\.[0-9]+)?$/i.test(g)) {
      var id = g.toUpperCase().replace(/\..*$/, ""), i = this.idIndex[id];
      if (i === undefined) return { error: "Ensembl ID " + id + " was not found in GENCODE v40 or in the results tables." };
      return { index: i };
    }
    var hit = this.symIndex[g] || this.symUpper[g.toUpperCase()] || [];
    if (hit.length === 0) return { error: "Symbol '" + g + "' was not found among the GENCODE v40 gene names." };
    if (hit.length > 1) return { error: "Symbol '" + g + "' belongs to more than one GENCODE v40 gene (not uniquely matched, NT2). Use an Ensembl ID.", nt: "NT2" };
    return { index: hit[0] };
  };

  Atlas.prototype.suggest = function (prefix, n) {
    var u = String(prefix || "").trim().toUpperCase(), a = this.symSorted, lo = 0, hi = a.length, out = [];
    if (!u) return out;
    while (lo < hi) { var mid = (lo + hi) >> 1; if (a[mid] < u) lo = mid + 1; else hi = mid; }
    for (var i = lo; i < a.length && out.length < n && a[i].lastIndexOf(u, 0) === 0; i++) out.push(this.D.sym[this.symUpper[a[i]][0]]);
    return out;
  };

  // the result of one gene (mirror of asdeq_gene_core and asdeq_gene_texts). fold: null for the default bound.
  Atlas.prototype.lookup = function (query, fold) {
    var m = this.match(query); if (m.error) return m;
    var D = this.D, M = this.M, C = D.co, z = M.z90, alpha = M.alpha, A28 = this.A28, self = this;
    var B = (fold === null || fold === undefined) ? M.bound : Math.log2(fold);
    var q = this.q(B), gi = m.index, nt = D.nt.substr(3 * gi, 3);
    var rows = this.coByGene[gi] || [];
    var cohorts = this.CN.map(function (cn, k) {
      var j = rows.filter(function (x) { return C.c[x] === k; })[0];
      if (j === undefined) return { cohort: cn, tested: false, nt: nt.charAt(k) === "3" ? "NT3" : "NT1", label_single: "Not testable",
        label_atlas: "Not testable", label_single_main: "Not testable", label_atlas_main: "Not testable" };
      var is28 = k === A28, ch = C.ch[j] === 1, b = C.b[j], se = C.se[j];
      var ms = labSingle(ch, C.lo[j], C.hi[j], B), ma = labAtlas(ch, q.co[j], alpha);
      var br = is28 ? self.coResc.b[j] : null, sr = is28 ? self.coResc.se[j] : null;
      var lor = is28 ? br - z * sr : null, hir = is28 ? br + z * sr : null;
      var e = Math.abs(b) + z * se, er = is28 ? Math.abs(br) + z * sr : -Infinity;
      return { cohort: cn, tested: true, nt: null, b: b, se: se, lo: C.lo[j], hi: C.hi[j], p: C.p[j], changed: ch,
        tost: tost(b, se, B), q_tost: q.co[j], label_single_main: ms, label_atlas_main: ma,
        label_single: fbLabel(ms, inside(lor, hir, B), is28), label_atlas: fbLabel(ma, q.coR[j] < alpha, is28),
        smallest_fold_main: Math.pow(2, e), smallest_fold: Math.pow(2, Math.max(e, er)), rules_out: Math.max(e, er) < B,
        b_resc: br, se_resc: sr, lo_resc: lor, hi_resc: hir, q_tost_resc: is28 ? q.coR[j] : null };
    });
    var pi = this.plByGene[gi], pooled;
    if (pi === undefined) {
      pooled = { tested: false, nt: "NT8", k: 0, label_single: "Not testable", label_atlas: "Not testable",
        label_single_main: "Not testable", label_atlas_main: "Not testable", has28: false };
    } else {
      var P = this.pool[pi], ms2 = labSingle(P.ch, P.lo, P.hi, B), ma2, fa2, qv, qr;
      if (P.k >= 2) { qv = q.pl[pi]; qr = q.plR[pi]; ma2 = labAtlas(P.ch, qv, alpha); fa2 = fbLabel(ma2, qr < alpha, P.has28); }
      else { var own = cohorts.filter(function (c) { return c.tested; })[0]; qv = own.q_tost; qr = own.q_tost_resc; ma2 = own.label_atlas_main; fa2 = own.label_atlas; }
      var e2 = Math.abs(P.b) + z * P.se, er2 = P.has28 ? Math.abs(P.br) + z * P.sr : -Infinity;
      pooled = { tested: true, nt: null, k: P.k, cohorts: P.cohorts, b_p: P.b, se_p: P.se, lo: P.lo, hi: P.hi, p: P.p, Q: P.Q, Qp: P.Qp,
        changed: P.ch, tost: tost(P.b, P.se, B), q_tost: qv, label_single_main: ms2, label_atlas_main: ma2,
        label_single: fbLabel(ms2, inside(P.lor, P.hir, B), P.has28), label_atlas: fa2,
        smallest_fold_main: Math.pow(2, e2), smallest_fold: Math.pow(2, Math.max(e2, er2)), rules_out: Math.max(e2, er2) < B,
        single_cohort: P.k === 1, platform_flag: M.platform_flag && P.has28, has28: P.has28,
        b_p_resc: P.br, se_p_resc: P.sr, lo_resc: P.lor, hi_resc: P.hir, q_tost_resc: qr };
    }
    // leave one cohort out (k = 3 genes): fixed-effect pool of the other two, main and rescaled; Changed is the stored BH call
    var loo = (this.looByGene[gi] || []).map(function (i) {
      var om = D.loo.om[i], keep = rows.filter(function (x) { return C.c[x] !== om; }).sort(function (a, b) { return C.c[a] - C.c[b]; });
      var sw = 0, swb = 0, swr = 0, swbr = 0;
      keep.forEach(function (x) { var w = 1 / (C.se[x] * C.se[x]), wr = 1 / (self.coResc.se[x] * self.coResc.se[x]); sw += w; swb += w * C.b[x]; swr += wr; swbr += wr * self.coResc.b[x]; });
      var bp = swb / sw, sp = Math.sqrt(1 / sw), br = swbr / swr, sr = Math.sqrt(1 / swr), keep28 = om !== A28;
      var ms = labSingle(D.loo.ch[i] === 1, bp - z * sp, bp + z * sp, B);
      return { omitted: self.CN[om], b_p: bp, se_p: sp, lo: bp - z * sp, hi: bp + z * sp, label_single_main: ms,
        label_single: fbLabel(ms, keep28 ? inside(br - z * sr, br + z * sr, B) : null, keep28),
        lo_resc: keep28 ? br - z * sr : null, hi_resc: keep28 ? br + z * sr : null };
    });
    var ri = this.reByGene[gi], re = null;
    if (ri !== undefined) {
      var R = D.re, chr = R.ch[ri], msr = chr === -1 ? null : labSingle(chr === 1, R.lo[ri], R.hi[ri], B);
      re = { b_re: R.b[ri], se_re: R.se[ri], lo_re: R.lo[ri], hi_re: R.hi[ri], p_re: R.p[ri], tau2: R.tau2[ri],
        label_single_main: msr, label_single: msr === null ? null : fbLabel(msr, inside(R.lo_r[ri], R.hi_r[ri], B), true),
        lo_re_resc: R.lo_r[ri], hi_re_resc: R.hi_r[ri] };
    }
    // the fixed display texts that apply (mirror of asdeq_gene_texts)
    var ids = [], L = [];
    cohorts.forEach(function (c) { L.push(c.label_single, c.label_atlas); }); L.push(pooled.label_single, pooled.label_atlas);
    if (L.indexOf("Changed") >= 0) ids.push("G1");
    if (loo.some(function (l) { return l.label_single === "Changed"; }) || (re && re.label_single === "Changed")) ids.push("G2");
    if (pooled.platform_flag) ids.push("G3");
    if (pooled.k >= 2) ids.push("G4");
    ids.push("G5");
    if (re && re.label_single === null) ids.push("G6");
    if (pooled.single_cohort) ids.push("G7");
    if (cohorts[A28].tested) ids.push("G8");
    cohorts.forEach(function (c) { if (c.nt && ids.indexOf(c.nt) < 0) ids.push(c.nt); });
    if (pooled.nt && ids.indexOf(pooled.nt) < 0) ids.push(pooled.nt);
    return { query: { input: query, ensembl: D.ids[gi], symbol: D.sym[gi] || null, bound_log2: B, bound_fold: Math.pow(2, B),
             default: fold === null || fold === undefined }, cohorts: cohorts, pooled: pooled, loo: loo, re: re, texts: ids };
  };

  root.ASDeqCore = { Atlas: Atlas, pnorm: pnorm, bh: bh, tost: tost, erfc: erfc };
})(typeof window !== "undefined" ? window : globalThis);
