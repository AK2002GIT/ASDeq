# ASDeq

**What autistic-cortex expression data can rule out, gene by gene.**

ASDeq is an R package and a one-gene web page built on an atlas of case-control expression differences in the autistic
human cortex. Most genes in such studies are "not significant", and a "not significant" gene is usually read as unchanged.
ASDeq tests that reading. For each gene, it reports whether the data show the gene to be **Equivalent** (any change is
smaller than a set bound), whether the data are **Inconclusive** (they cannot tell), or whether the gene is **Changed
(screening)**, and it gives the **smallest excludable change**: the smallest fold change that the data can rule out.

Status: version 1.0.1, data version 2 (15 November 2026). The numbers below are those of this data version.

## What is inside

The package and the page use the pooled bulk cortex atlas.

| Source | Platform | Use |
|---|---|---|
| GSE64018 | RNA-seq, bulk cortex | cohort reading |
| GSE28521, model B | microarray, bulk cortex | cohort reading, with the array-scale check |
| Velmeshev 2019, tissue level | single-nucleus RNA-seq, at tissue level | cohort reading |
| fixed-effect pool | | pooled reading, plus leave-one-cohort-out and random-effects readings |

28,002 genes are measured by at least one cohort; 17,443 by two or three. The package holds derived statistics only (log2
fold changes, standard errors, P values, labels), never counts or donor-level data.

## Install

```r
install.packages("remotes")
remotes::install_github("AK2002GIT/ASDeq")

# or from a local copy of the repository
remotes::install_local("path/to/ASDeq_pkg")
```

R 4.1 or later. Imports: data.table, Matrix, metafor.

## Use

```r
library(ASDeq)

# one gene, by symbol or Ensembl ID
asdeq_gene("G6PD")
asdeq_gene("ENSG00000160211")

# the same gene with a bound of your own (a fold change above 1)
asdeq_gene("G6PD", bound = 1.5)

# a gene set (package only; needs the reference shuffle files, see "Data files")
asdeq_set(list(my_set = c("GENE1", "GENE2", "GENE3", "GENE4", "GENE5")))
```

Every printed result ends with fixed notes (texts G1 to G8, S1 to S8 and the Not testable codes NT1 to NT8). Read each
label together with its notes.

The web page (`site/index.html`) gives the same one-gene result in a browser. It runs offline: open the file with a double
click. Nothing typed into it is sent anywhere. Gene sets are in the R package only.

## The labels

| Label | Meaning |
|---|---|
| Changed (screening) | The test, calibrated on shuffled-label runs, calls a change. This is a screening label, because its false discovery rate was above 5% in validation (see Validation). |
| Equivalent | The whole 90% confidence interval lies inside the bound (default +/-0.263 log2, about 1.2-fold), and the gene is not Changed (screening). |
| Inconclusive | Neither: the data cannot rule out a change of the size of the bound. |
| Not testable | The gene could not be tested in this reading; a code (NT1 to NT8) says why. |

Two readings are given. The **single-gene reading** is right when you chose the gene before looking at the atlas. The
**atlas-wide reading** is adjusted for all genes tested (Benjamini-Hochberg over the TOST P values) and is right when
you pick genes from the atlas. The **smallest excludable change** is 2^(|b| + 1.645 x SE), where b is the log2 fold
change and SE its standard error.

The default bound of +/-0.263 log2 (+/-1.2-fold) is a default that you can change; it is also the default fold-change
threshold of the treat() function of the limma package. With a bound of your own, Equivalent and Inconclusive are
recomputed; Changed (screening) does not depend on the bound.

## The array-scale check

GSE28521 is a microarray. For genes with padj < 0.05 in GSE64018, its fold changes are about one third of the RNA-seq
ones (slope 0.334; 90.2% of signs agree). On the array a change is shrunken but its standard error is not, so Equivalent
is reached too easily. For this reason, every single-gene row that includes GSE28521 is computed a second time with the
array's estimate and standard error divided by 0.334, which puts the array on the RNA-seq scale. Equivalent is kept only
if it holds on both scales; otherwise the row is Inconclusive. The smallest excludable change is the larger of the two
values. This applies to the cohort row of GSE28521, the pooled row, the leave-one-cohort-out rows that keep GSE28521 and
the random-effects row. The labels before the check are returned beside the result (columns ending in `_main`) and are
not the result.

Gene-set labels do not carry this check, which was designed and tested for single genes (text S8).

## Validation, with every failure

The rules, thresholds and seeds were fixed in advance in a dated pre-specification with dated amendments, before the values
they judge were read. Every failure is reported here in full.

**Passed**

- V1, reproduction: the package gives the same numbers as the original per-cohort analysis code for the reference gene
  G6PD, in every cohort and in the pooled row.
- V3, planted 1.2-fold changes: 4.63% of planted genes were called Equivalent in the single-gene reading (40 seeds; at
  most 5% allowed).
- V3-platform, with the array-scale check: when the array showed 33%, 50% or 75% of a planted 1.2-fold change, 3.6%,
  3.0% and 2.1% of the planted genes (two or three cohorts, single-gene reading) were called Equivalent (40 seeds each;
  at most 5% allowed).
- V4, repaired rule: with the shuffle-calibrated Changed rule, 2 of 50 shuffled-label runs (new seeds) had at least one
  false pooled Changed gene (at most 5 allowed).
- V5, platform agreement: GSE28521 model B and GSE64018 agree in sign for 669 of 742 genes with padj < 0.05 in GSE64018
  (90.2%; binomial P 1.9e-121; more than 50% required).
- V6, reproducibility: the same seed run twice gives identical results.
- Usefulness: 6.55% of the genes with two or three cohorts (1,143 of 17,443) are Equivalent in the atlas-wide reading
  (at least 5% required); 26.4% (4,607) in the single-gene reading.

**Failed or limited**

- V4, first run: the first Changed rule (Benjamini-Hochberg) gave at least one false pooled Changed gene in 12 of 50
  shuffled-label runs (at most 5 allowed), because hidden structure in the cohorts lines up with the groups. The rule
  was replaced by the shuffle-calibrated rule above.
- V2, false discoveries of Changed (screening): over 40 seeds, the mean share of false calls was 5.74% (strong planted
  changes) and 5.91% (weak, 1.2-fold), above the 5% target (medians 1.3% and 0%; the excess came from 5 seeds). Changed
  is therefore a screening label, and Equivalent, Inconclusive and the smallest excludable change are the validated
  outputs. In the weak setting, Changed (screening) found about 13% of the planted changes.
- V3, the same design on new seeds (241 to 280), without the array-scale check: 5.02% of planted genes were called
  Equivalent, just above the 5% limit (15 of 40 seeds above 5%). With the check, 1.45%.
- V3-platform, without the array-scale check: 21.5%, 16.0% and 9.2% of planted genes were called Equivalent at 33%, 50%
  and 75% array scale (FAIL). This failure is the reason every single-gene label of ASDeq carries the array-scale check.
- Dependence on the array. In the single-gene reading, 4,259 of the 4,578 Equivalent genes (93.0%) stay Equivalent
  without GSE28521. In the atlas-wide reading 537 of 1,142 stay, and 573 of 17,135 (3.34%) are Equivalent without it.
  Part of this drop comes from the Benjamini-Hochberg adjustment running over a different set of P values once GSE28521
  is removed, not only from the array.
- Gene sets, positive control (S2): oxidative phosphorylation was not called Changed in the pooled reading (pooled mean
  -0.1012, 90% CI -0.2014 to -0.0009, shuffle P 0.109, that is 22 of 201; labelled Equivalent). Gene-set labels are
  therefore supported only by planted sets and shuffled-label runs, and Changed (screening) for sets is a screening
  label.

What the atlas shows, in one line: of the 12,867 genes that Gandal et al. (2022) call not significant and that ASDeq
measures in two or more cohorts, 11,917 (92.6%) are Inconclusive in the atlas-wide reading, 949 (7.4%) are Equivalent
and 1 is Changed (screening).

## Known limits

- 1,146 of the 28,002 result IDs are not in GENCODE v40 and have no gene name; they are found by Ensembl ID only.
- Donor overlap: GSE64018 and GSE28521 model A share donors, and Gandal 2022 shares donors with both. The pooled reading
  uses GSE28521 model B and leaves out the Velmeshev 2019 donors shared with the other cohorts (text G4).
- The pooled reading is a fixed-effect pool of at most three cohorts; the random-effects and leave-one-out readings are shown
  beside it, and their Changed is a Benjamini-Hochberg call that was not shuffle-calibrated (text G2).
- The Wamsley 2024 rows and the development data are not in this version.

## Data files and licences

- Inside the package (`inst/extdata`): the pooled bulk cortex table, the expression deciles and the display texts.
- Downloaded once and cached (`asdeq_data_dir()`): three files of reference shuffles, one per cohort. Each holds the gene-level
  estimates and standard errors of 200 refits with shuffled diagnosis labels. They are shipped for all three cohorts because
  they hold only gene-level summary statistics of whole cohorts, with no sample-level value, so no donor can be identified
  from them.
- Never shipped: read counts, donor IDs, the Gandal 2022 and SFARI tables.
- Code: MIT licence (`LICENSE`). Data: derived statistics of public datasets; cite the original studies. Gandal et al.
  2022 (Nature 611(7936):532-539, doi 10.1038/s41586-022-05377-7, PMID 36323788) is CC BY 4.0 and is used for comparison
  only. BrainSpan data, needed only by a later layer, are for noncommercial use with the Allen Institute citation.

## Rebuild from the raw data

`asdeq_rebuild()` runs the analysis again on your own computer, starting from the raw data, and writes the package data
files. The default is a dry run: it checks the scripts, the input files and the R packages and prints the plan with the
run times measured in the research run. A real run needs `dry_run = FALSE`.

```r
plan <- asdeq_rebuild(source_dir = "path/to/source_folder")   # dry run: checks and prints the plan
plan$problems                                                 # anything missing
```

The source folder holds `data/raw/` (the downloaded data) and `codework/` (the stored per-cohort results of the original
analysis). The stages run in this order:

| Stage | What it does | Time in the research run |
|---|---|---|
| `cohorts` | Reruns the per-cohort analyses of GSE64018, GSE28521 and Velmeshev et al. (2019) from the raw files with the original scripts R/01 to R/05, then compares every part that the later stages read with the stored per-cohort results and stops if one differs | about 12 min; R/05 needs about 8 GB of free memory |
| `atlas` | Velmeshev tissue-level refit, platform check and the atlas of all layers | 5 to 20 min |
| `development` | Full-gene read of the Velmeshev et al. (2023) development file (off by default) | 5 to 15 min |
| `reference` | The 200 reference shuffles of the real data | about 1 to 1.5 h |
| `labels` | Shuffle-calibrated Changed (screening) labels and the reproduction check | a few minutes |
| `files` | The package data files: pooled bulk cortex table with the array-scale check, expression deciles, shuffle files, manifest | 2 to 5 min |

Raw files that the cohorts stage reads, in `data/raw/`:

- GSE64018 (NCBI GEO): `GSE64018_series_matrix.txt.gz` and `GSE64018/GSE64018_countlevel_12asd_12ctl.txt.gz`. GSE28521
  (NCBI GEO): `GSE28521_series_matrix.txt.gz` and the platform file `GPL6883.soft.gz`. The scripts download these four
  from GEO when they are missing.
- Velmeshev et al. (2019), UCSC Cell Browser dataset "autism": the cell annotation file `Velmeshev2019/meta.tsv`, and
  `rawMatrix.zip` unpacked into `Velmeshev2019/rawMatrix/` (`matrix.mtx`, `genes.tsv`, `barcodes.tsv`).
- The supplementary files `41586_2022_5377_MOESM3_ESM.xlsx`, `_MOESM5_ESM.xlsx` and `_MOESM10_ESM.xlsx` of Gandal et al.
  (2022) in `Gandal2022/`, the SFARI Gene export (one `.csv` file in `SFARI/`) and the BrainSpan files
  (`expression_matrix.csv`, `rows_metadata.csv`, `columns_metadata.csv`) in `BrainSpan/`. R/04 reads them for look-ups of
  the original analysis; R/05 uses its list of donors shared with Gandal et al. (2022) to leave those donors out.

The md5 of every input is listed in `inst/cohorts/cohorts_inputs.csv`; `check_md5 = TRUE` compares them in the dry run.
The original run used R 4.6.0 with the package versions in `inst/cohorts/package_versions.csv` (the MSigDB gene sets come
from msigdbr 26.1.1). With other versions some results of the original scripts can differ; the cohorts stage lists every
part that differs and stops only when a part that ASDeq reads differs.

The later stages read the stored per-cohort results that the cohorts stage has checked, and the other layers of the
research atlas, which are not shipped in the package, from `codework/results`. The scripts are copied unchanged, with md5
lists: the per-cohort scripts of the original analysis and their `settings.R` in `inst/cohorts`, and the research scripts
in `inst/pipeline`. Their comments keep the names used during the research.

## Citation

Balasundar A (2026) ASDeq v1.0.1: an equivalence resource for gene expression in the autistic human cortex. Zenodo.
https://doi.org/10.5281/zenodo.24937940
