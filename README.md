# deseq2-lfcshrink-check

Audit a saved `DESeqDataSet` for the count-provenance mismatch reported in [DESeq2 issue #136](https://github.com/thelovelab/DESeq2/issues/136).

When `DESeq()` replaces outliers, it refits those genes on the replaced counts, stores the matrix as `assays(dds)[["replaceCounts"]]`, and puts the original counts back in `counts(dds)`. On older DESeq2 releases, and by default on current releases, `lfcShrink(..., type = "apeglm")` and `type = "normal"` then fit the shrunken fold changes on those original counts. The dispersions, Wald p-values, and `padj` values still come from the replaced fit. For a refit gene, the shrunken log2 fold change can move far from the MLE and can change sign. `type = "ashr"` shrinks the refit MLE and standard error, so it does not re-read the count matrix.

This repository is a small command-line check. It does not refit your study and it does not modify the input object or `.rds` file.

## Who should run this

Run the audit if all of the following are true:

- The design has at least 7 replicates in the smallest group, so `DESeq()` can replace outliers (`minReplicatesForReplace = 7` by default).
- You reported, or plan to report, shrunken fold changes from `lfcShrink()` with `type = "apeglm"` or `type = "normal"`.
- The analysis was run with a DESeq2 install that still uses the original counts for those two shrinkage methods. That includes older Bioconductor releases, lab HPC containers, and pinned `renv` libraries. Newer DESeq2 releases that add an opt-in `useReplaced = TRUE` argument keep the same default behavior, so `lfcShrink()` still fits `apeglm` and `normal` on the original counts unless that argument is set.

If `DESeq()` did not write a `replaceCounts` assay, the audit reports that the object is not affected and exits successfully.

## Quickstart

CLI:

```bash
git clone https://github.com/marowa-labs/deseq2-lfcshrink-check.git deseq2-lfcshrink-check
cd deseq2-lfcshrink-check
Rscript check_dds.R --dds /path/to/dds.rds --coef condition_B_vs_A --out results/
```

R:

```r
source("check_dds.R")
dds <- readRDS("/path/to/dds.rds")
check_dds(dds, coef = "condition_B_vs_A", out = "results/")
```

If `--coef` is omitted and `resultsNames(dds)` contains exactly one non-intercept coefficient, that coefficient is used. Otherwise the available names are printed.

Dependencies are base R, `DESeq2`, and `apeglm`. `ashr` is optional; if it is missing, the audit continues and leaves `ashr_lfc` empty.

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("DESeq2", "apeglm"))
install.packages("ashr")  # optional
```

## What the audit compares

For the chosen coefficient, each refit gene is compared across:

- the unshrunken refit MLE from `results(dds, name = coef)`
- `lfcShrink()` on the object as saved, which is the default shipped behavior
- `lfcShrink()` on a copy whose counts have been replaced with `assay(dds, "replaceCounts")`
- `lfcShrink(..., type = "ashr")`, when `ashr` is installed

Genes that were not refit are expected to give the same shrunken fold change with either count matrix. The summary reports the largest difference on those genes as a consistency check.

Outputs, written to `--out`:

- `affected_genes.csv`: one row per refit gene
- `summary.md`: a one-page note suitable to share with a PI

`crosses_lfc_threshold` is `TRUE` when `default_lfc` and `replaced_lfc` fall on opposite sides of `--lfc-threshold` (default 1): one absolute fold change is at least the threshold and the other is below it.

`material_change` is `TRUE` when the default shrunken LFC and the `replaceCounts` LFC have opposite signs, when their absolute difference is at least `--lfc-threshold` (default 1), or when the gene has `padj` below `--padj-threshold` (default 0.05) and the default shrunken LFC has the opposite sign from the MLE.

## Example

`example/issue136.R` rebuilds the 8-versus-8 simulation from the issue report (`set.seed(7)`, 60 injected counts of 5000), saves `dds.rds`, and runs this checker.

A recorded run of that example is in [`example/sample_summary.md`](example/sample_summary.md) and [`example/sample_affected_genes.csv`](example/sample_affected_genes.csv). That run used R 4.3.3, DESeq2 1.42.1, apeglm 1.24.0, and ashr 2.2.63.

```text
Refit genes:          66
Sign flips vs MLE:    36 default; 0 on replaceCounts
Also checked type = normal: 36 default sign flips vs MLE; 0 on replaceCounts
ashr sign flips vs MLE on refit genes: 0
```

One of the refit genes matches the values reported in the issue: MLE 0.79, default apeglm -7.21, and apeglm on `replaceCounts` 0.27 (`gene625`).

```bash
Rscript example/issue136.R
Rscript tests/test_check_dds.R
```

## Credits

The count mismatch was reported by Jaret Arnold (`@musharna`) in [thelovelab/DESeq2#136](https://github.com/thelovelab/DESeq2/issues/136). Thanks to the DESeq2 maintainers for documenting the default behavior and for adding `useReplaced` so a replacement-consistent `lfcShrink()` fit can be requested directly.

## Need help auditing your dataset or rebuilding your RNA-seq pipeline?

[Contact / Re-Check service link]

## License

MIT. See [LICENSE](LICENSE).
