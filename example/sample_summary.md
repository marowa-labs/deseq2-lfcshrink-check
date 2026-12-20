# deseq2-lfcshrink-check summary

**Outlier replacement occurred; default lfcShrink differs from the replacement-consistent fit on refit genes**

This audit checks whether default `lfcShrink()` fold changes on a saved `DESeqDataSet` match the outlier-replaced fit described in [DESeq2 issue #136](https://github.com/thelovelab/DESeq2/issues/136). The input object and `.rds` file are not modified.

## Dataset

- Input: `example/output/dds.rds`
- Genes: 2000
- Samples: 16
- Coefficient: `condition_B_vs_A`
- Shrinkage type audited: `apeglm`
- LFC threshold for flags: 1
- padj threshold for flags: 0.05
- `replaceCounts` assay: present
- Genes marked refit (`mcols(dds)$replace`): 66

## Comparison on refit genes

- Default `lfcShrink` sign flips versus the refit MLE: 36
- Same comparison after substituting `replaceCounts`: 0
- Default LFC sign flips versus the replacement-consistent LFC: 36
- Material changes: 64
- Maximum absolute LFC difference, default versus `replaceCounts`, refit genes: 10.335
- Maximum absolute LFC difference on genes that were not refit: 0.000000
- Also checked `type = "normal"`: 36 default sign flips versus the MLE; 0 after substituting `replaceCounts`.
- `lfcShrink(..., type = "ashr")` sign flips versus the MLE on refit genes: 0.

## What the flags mean

- `sign_flip_vs_mle`: default shrunken LFC and the refit MLE have opposite signs.
- `sign_flip_vs_replaced`: default shrunken LFC and the `replaceCounts` shrunken LFC have opposite signs.
- `crosses_lfc_threshold`: `default_lfc` and `replaced_lfc` fall on opposite sides of the absolute LFC threshold 1.
- `significant_padj`: refit Wald `padj` is below 0.05.
- `material_change`: a sign flip versus `replaceCounts`, an absolute LFC difference of at least 1, or a significant gene whose default shrunken LFC has the opposite sign from the MLE.

## Largest refit-gene differences

| gene | baseMean | padj | MLE | default | replaceCounts | ashr | sign flip vs MLE |
|---|---:|---:|---:|---:|---:|---:|---|
| gene1822 | 3.4 | 0.0044 | -3.39 | 6.40 | -2.76 | -1.77 | TRUE |
| gene766 | 2.9 | 0.2754 | -1.36 | 6.92 | -0.61 | -0.72 | TRUE |
| gene625 | 2.8 | 0.6060 | 0.79 | -7.21 | 0.27 | 0.38 | TRUE |
| gene1141 | 6.0 | 0.0264 | -1.52 | 6.00 | -1.21 | -1.15 | TRUE |
| gene1124 | 4.5 | 0.9476 | 0.09 | -6.87 | 0.04 | 0.05 | TRUE |
| gene359 | 7.8 | 0.0354 | 1.76 | -5.58 | 1.31 | 1.20 | TRUE |
| gene1155 | 4.3 | 0.9701 | -0.05 | 6.87 | -0.02 | -0.03 | TRUE |
| gene1285 | 6.8 | 0.0981 | -1.14 | 5.91 | -0.85 | -0.86 | TRUE |
| gene1354 | 12.9 | 0.0037 | 2.19 | -4.69 | 1.85 | 1.57 | TRUE |
| gene1092 | 9.1 | 0.0760 | -1.51 | 5.32 | -1.05 | -1.02 | TRUE |

## Interpretation

For the genes listed in `affected_genes.csv`, the default `lfcShrink()` result was computed from the original counts, while the MLE, dispersion, and p-values come from the outlier-replaced fit. Re-running `lfcShrink()` after assigning `counts(dds) <- assay(dds, "replaceCounts")` on a copy of the object makes the shrunken fold changes consistent with that replaced fit. Newer DESeq2 releases that add an opt-in `useReplaced = TRUE` argument can request the same replacement-consistent fit; default behavior remains unchanged. `type = "ashr"` does not use the count matrix and is the appropriate comparison when only the refit MLE and standard error should be shrunk.

## Software

- deseq2-lfcshrink-check 0.1.0
- R 4.3.3
- DESeq2 1.42.1
- apeglm 1.24.0
- ashr 2.2.63

Issue #136 was reported by Jaret Arnold (`@musharna`). DESeq2 maintainers documented the default count provenance and later added `useReplaced`.
