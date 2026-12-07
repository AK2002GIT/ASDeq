# ASDeq package: decisions of chat T-5 (27 Oct 2026)

- Layout: ASDeq/ holds research_record/ (snapshot copy of the old research folder with an md5 list), release_assets/ (large data files, outside git) and ASDeq_pkg/ (this folder: package, site, dev scripts, notes; the only folder that becomes the GitHub repository).
- The old research folder stays untouched and runnable inside the cortex paper folder; the package has its own RStudio project.
- Functions: asdeq_gene(), asdeq_set(), asdeq_rebuild(), asdeq_data().
- Three data tiers, derived statistics only, never counts: (1) the L1 tables inside the package (inst/extdata); (2) a layers file (L2, L3, L4) and a separate BrainSpan file, downloaded once and cached; (3) the 200 reference shuffles, exact doubles, one file per cohort, downloaded once and cached. Files of tiers 2 and 3 are built in release_assets/ and are never committed.
- Never shipped: Gandal 2022 and SFARI tables, dev_group_sums.rds, dev_checkpoint.rds (summed counts), donor IDs (the Individual column), the old-BH label columns of the L1 tables.
- Gene table trimmed to ensembl, symbol, gene_type, chr.
- Fixed display texts in inst/extdata/display_texts.csv (G1 to G5, S1 to S7); a test fails when a label is printed without its text.
- Web page (site/): one gene only; gene sets are package-only.
- Tests: T1 rules on made-up numbers, T2 display texts, T3 data integrity, T4 G6PD reproduction (V1), T5 oxidative phosphorylation set reproduction (needs shuffles), T6 rebuild dry run. R CMD check: 0 errors and 0 warnings; GitHub Actions on Ubuntu and Windows.
- Private repository until the cortex-paper preprint. Ak performs every step that touches the internet.

# Chat T-5c (27 Oct 2026): rebuild function, pipeline copies, workflow, checks

- asdeq_rebuild() (R/rebuild.R): dry run by default; stages atlas, development (off by default), reference, labels, files. Runs the research scripts in their own R processes. Scripts are copied unchanged into inst/pipeline (11 files, md5 list in inst/pipeline/pipeline_manifest.csv, all equal to the verified research record). R/18 runs only its parts 1 and 2 (part 3 needs the old validation runs). The files stage ports dev/03 and dev/08 (sections 1 and 2) and compares its output with the data files of the installed package.
- inst/pipeline/** is marked -text in .gitattributes (R/20 and the input list have Windows line endings; the tests compare md5).
- The GitHub Actions workflow is dev/R-CMD-check.yaml. It has to be copied by hand to .github/workflows/R-CMD-check.yaml (the remote tools refuse to write into .github). Warnings fail the run; the tests that need the shuffle files skip themselves there.
- Not built yet (checked 27 Oct 2026): the layers file (L2, L3, L4, BrainSpan, tier 2 above). asdeq_gene() and asdeq_set() use only L1.
- The full rebuild from the raw data (hours) is not part of the tests. What is tested: the dry run, the md5 of the pipeline copies, settings.R, the runner (own R process, stop marker) and the files stage on made-up results (tests/testthat/test-rebuild.R); dev/10 runs the files stage on the real saved results and compares with the package data.

## Known notes for the README (T-5b writes the README)

- Validation: the first V4 run failed (hidden structure in the cohorts; T-3); the repaired rule (Amendment 8) passed V4 on new seeds (2 of 50 shuffles with a pooled Changed gene). V2 false discovery missed its 5% target (mean 0.0574 strong, 0.0591 weak) and is reported, not a gate (Amendment 9); Changed is a screening label. Gate V = V1, V3, V4, V5, V6. All failures are reported in full (claude/log/T-3b.md).
- Gene-set mode: gate S2 (positive control, oxidative phosphorylation) FAILED. Pooled mean -0.1012 (90% CI -0.2014 to -0.0009), shuffle P 0.109 (exactly 22/201 = 0.1095; Amendment 11 text says 0.110, rounded twice), label Equivalent, not Changed. Set labels are validated by planted truth and null shuffles; Changed (screening) for sets is screening only (Amendment 11, claude/log/T-4.md).
- 1,146 of the 28,002 result IDs are not in GENCODE v40 and have no gene name; they are found by Ensembl ID only (symbol NA).
- Gandal 2022 licence: still to confirm on the article page; its table is not shipped (the package never contains Gandal 2022 or SFARI data).
- BrainSpan: noncommercial use with the Allen Institute citation (when the layers file exists).
- Shuffle files are shipped for all three cohorts (derived statistics only; README line on the re-identification reasoning).
- Platform flag ON (GSE28521 slope 0.334 below the 0.5 rule): every pooled reading carries "platform scales differ".

# Chat T-5d (15 Nov 2026): array-scale check adopted, static page, README

- Amendment 13 of ../research_record/docs/prespecification.md (written 15 Nov 2026; approved by starting dev/15_batch_T5d.R)
  records the results of Amendment 12 and fixes how the package adopts the fallback label of A12.3 (data version L1-2).
- R/fallback.R: the array-scale check, written again from fb_apply() of research R/25. Applied to the GSE28521 cohort rows, the
  pooled rows, the leave-one-out rows that keep GSE28521 and the random-effects rows (refitted with the array rescaled; Ak's
  choice). label_single, label_atlas, smallest_fold and rules_out_1.2 hold the values after the check; the main (A8) values are
  kept as *_main. A user bound applies the check at that bound. Gene sets are not changed (text S8).
- asdeq_build_files() applies the check, so the files stage of asdeq_rebuild() builds L1-2 directly.
- Display texts: G3 and G5 changed, G8 and S8 new; the laptop folder path in G5 removed. The roxygen example of
  asdeq_rebuild() uses a generic path.
- dev/13_T5d_fallback.R builds L1-2 and checks it against research results/atlas/atlas_L1_fallback_labels_A12.rds (A13.12)
  before it replaces inst/extdata/asdeq_L1.rds; the old L1-1 file is kept in ..\rebuild_check\T5d.
- Static page (site/): index.html, asdeq_core.js (the package rules in JavaScript, no library) and asdeq_data.js (made by
  dev/14_build_site.R). Opens offline with a double click; nothing is sent anywhere. One gene only; gene sets stay in R.
  dev/site_check.js compares the page code with the R results for every stored row and for 301 genes at three bounds
  (node dev/site_check.js site ../rebuild_check/T5d/site_check.json).
- README.md: full draft with every failure note; to be proofread on LM Studio.
- Still open: copying dev/R-CMD-check.yaml to .github/workflows by hand; the repository setup (Ak, GitHub Desktop); whether gene
  sets get the array-scale check (T-7); the layers file (L2 to L4) is still not built.

# Chat T-5i (7 Dec 2026): page badge removed, version 1.0.1

- site/index.html: the header badge "working name, development version" and its two .badge style rules removed; nothing else changed.
- site/asdeq_data.js: only "package_version" changed from 1.0.0 to 1.0.1 (edited in place; the page data were not rebuilt, so
  "page data built 2026-12-07 11:01" stays true). dev/14_build_site.R would give the same file apart from that time stamp.
- DESCRIPTION Version 1.0.1; README: "(ASDeq is a working name.)" removed (Ak's choice) and status line 1.0.1; NEWS.md added.
- inst/extdata/release_manifest.csv unchanged: the three shuffle files stay assets of release v1.0.0 (same files, same md5).
- Files before the change: ..\rebuild_check\T5i\before. Checks: node dev/site_check.js, then source("dev/18_T5i_check.R").

# Chat T-5j (7 Dec 2026): repository made public, download test without a token
- Ak made AK2002GIT/ASDeq public (17:52 IST). dev/19_T5j_public_download.R runs as a visitor (GITHUB_PAT and GITHUB_TOKEN off,
  empty cache through R_USER_CACHE_DIR, temporary library): repository public yes; release v1.0.1 tarball downloaded without a
  token and installed (1.0.1); the three shuffle files downloaded from release v1.0.0 with matching md5s; asdeq_set() on the
  oxidative phosphorylation control gave the research labels in all four readings (largest difference 4.4e-16). Passed in 1 min
  (log dev/logs/19_T5j_public_download_log.txt). No package code or data changed.
