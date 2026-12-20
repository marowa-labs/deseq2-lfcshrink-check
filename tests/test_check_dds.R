#!/usr/bin/env Rscript
# Self-contained tests for deseq2-lfcshrink-check.

test_repo_root <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) == 1L) {
    script_path <- sub("^--file=", "", file_arg)
    if (file.exists(script_path)) {
      return(dirname(dirname(normalizePath(script_path))))
    }
  }
  wd <- normalizePath(getwd())
  if (file.exists(file.path(wd, "check_dds.R"))) return(wd)
  if (file.exists(file.path(dirname(wd), "check_dds.R"))) return(dirname(wd))
  stop("Could not find the repository root.", call. = FALSE)
}

repo_root <- test_repo_root()
source(file.path(repo_root, "check_dds.R"))

failures <- character()
passes <- 0L

assert_true <- function(condition, message) {
  if (!isTRUE(condition)) {
    failures <<- c(failures, message)
    cat("FAIL:", message, "\n")
  } else {
    passes <<- passes + 1L
    cat("PASS:", message, "\n")
  }
}

assert_equal <- function(actual, expected, message) {
  assert_true(isTRUE(all.equal(actual, expected)), paste0(message, " (got ", paste(actual, collapse = ","), ")"))
}

suppressPackageStartupMessages(library(DESeq2))

make_issue136_dds <- function() {
  set.seed(7)
  dds <- makeExampleDESeqDataSet(n = 2000, m = 16, betaSD = 1)
  idx <- sample(nrow(dds), 60)
  cnt <- counts(dds)
  cnt[cbind(idx, sample(ncol(dds), 60, replace = TRUE))] <- 5000L
  counts(dds) <- cnt
  DESeq(dds, quiet = TRUE)
}

make_small_dds <- function() {
  set.seed(1)
  dds <- makeExampleDESeqDataSet(n = 200, m = 8, betaSD = 1)
  DESeq(dds, quiet = TRUE)
}

tmpdir <- tempfile("deseq2-lfcshrink-check-tests-")
dir.create(tmpdir)

cat("Building issue #136 8-vs-8 DESeqDataSet...\n")
dds <- make_issue136_dds()
coef <- "condition_B_vs_A"
refit <- which(mcols(dds)$replace %in% TRUE)
mle <- results(dds, name = coef)$log2FoldChange

counts_before <- counts(dds)
mcols_before <- names(mcols(dds))
dds_path <- file.path(tmpdir, "issue136_dds.rds")
saveRDS(dds, dds_path)
md5_before <- unname(tools::md5sum(dds_path))

audit_ape <- check_dds(dds, coef = coef, type = "apeglm", quiet = TRUE)
audit_norm <- check_dds(dds, coef = coef, type = "normal", quiet = TRUE)

assert_true(length(refit) > 0L, "issue #136 reproduction refits at least one gene")
assert_true(audit_ape$n_refit == length(refit), "apeglm audit reports the refit-gene count")
assert_true(audit_ape$n_sign_flip_vs_mle > 0L, "default apeglm has sign flips on refit genes")
assert_true(audit_norm$n_sign_flip_vs_mle > 0L, "default normal has sign flips on refit genes")
assert_true(audit_ape$n_sign_flip_replaced_vs_mle == 0L, "apeglm on replaceCounts has 0 sign flips")
assert_true(audit_norm$n_sign_flip_replaced_vs_mle == 0L, "normal on replaceCounts has 0 sign flips")
assert_true(identical(counts(dds), counts_before), "check_dds does not mutate counts(dds)")
assert_true(identical(names(mcols(dds)), mcols_before), "check_dds does not rename mcols(dds)")
assert_true(identical(unname(tools::md5sum(dds_path)), md5_before), "check_dds does not modify the saved .rds")

dds_replaced <- dds
counts(dds_replaced) <- assay(dds, "replaceCounts")
non_refit <- setdiff(seq_len(nrow(dds)), refit)
ape_default <- lfcShrink(dds, coef = coef, type = "apeglm", quiet = TRUE)$log2FoldChange
ape_replaced <- lfcShrink(dds_replaced, coef = coef, type = "apeglm", quiet = TRUE)$log2FoldChange
norm_default <- lfcShrink(dds, coef = coef, type = "normal", quiet = TRUE)$log2FoldChange
norm_replaced <- lfcShrink(dds_replaced, coef = coef, type = "normal", quiet = TRUE)$log2FoldChange

assert_true(
  isTRUE(all.equal(ape_default[non_refit], ape_replaced[non_refit], tolerance = 1e-8)),
  "non-refit genes are identical for default and replaceCounts apeglm"
)
assert_true(
  isTRUE(all.equal(norm_default[non_refit], norm_replaced[non_refit], tolerance = 1e-8)),
  "non-refit genes are identical for default and replaceCounts normal"
)

if (requireNamespace("ashr", quietly = TRUE)) {
  ashr_lfc <- lfcShrink(dds, coef = coef, type = "ashr", quiet = TRUE)$log2FoldChange
  ashr_flips <- sum(sign(ashr_lfc[refit]) != sign(mle[refit]))
  assert_true(ashr_flips == 0L, "ashr does not flip refit-gene signs versus the MLE")
} else {
  cat("SKIP: ashr is not installed\n")
}

cat("Building small design without outlier replacement...\n")
dds_small <- make_small_dds()
assert_true(!"replaceCounts" %in% assayNames(dds_small), "small design has no replaceCounts assay")
small_out <- file.path(tmpdir, "small")
small_audit <- check_dds(dds_small, coef = "condition_B_vs_A", out = small_out, quiet = TRUE)
assert_true(identical(small_audit$status, "not_affected"), "small design is reported as not affected")
assert_true(small_audit$n_refit == 0L, "small design has 0 refit genes")
assert_true(nrow(small_audit$genes) == 0L, "small design writes 0 affected genes")
assert_true(file.exists(file.path(small_out, "summary.md")), "small design writes summary.md")
assert_true(
  grepl(
    "Not affected: no outlier replacement occurred in this DESeqDataSet",
    paste(readLines(file.path(small_out, "summary.md"), warn = FALSE), collapse = "\n"),
    fixed = TRUE
  ),
  "small design summary uses the not-affected wording"
)

# Invalid coefficient lists available names.
bad_coef <- tryCatch(
  check_dds(dds, coef = "not_a_real_coef", quiet = TRUE),
  error = function(e) e
)
assert_true(inherits(bad_coef, "error"), "invalid coef raises an error")
assert_true(
  grepl("condition_B_vs_A", conditionMessage(bad_coef), fixed = TRUE),
  "invalid coef lists available resultsNames"
)

# Omitted coef auto-selects the only non-intercept coefficient.
auto_audit <- check_dds(dds, coef = NULL, type = "apeglm", quiet = TRUE)
assert_true(identical(auto_audit$coef, "condition_B_vs_A"), "omitted coef auto-selects the only contrast")

# Unfitted object and non-DESeqDataSet inputs fail cleanly.
raw_dds <- makeExampleDESeqDataSet(n = 50, m = 8)
unfitted <- tryCatch(check_dds(raw_dds, quiet = TRUE), error = function(e) e)
assert_true(inherits(unfitted, "error"), "unfitted DESeqDataSet raises an error")
assert_true(
  grepl("DESeq() has not been run", conditionMessage(unfitted), fixed = TRUE),
  "unfitted DESeqDataSet error explains that DESeq() is required"
)
not_dds <- tryCatch(check_dds(data.frame(x = 1), quiet = TRUE), error = function(e) e)
assert_true(inherits(not_dds, "error"), "non-DESeqDataSet input raises an error")

# CLI end-to-end.
cli_out <- file.path(tmpdir, "cli")
rscript <- file.path(R.home("bin"), "Rscript")
cli_status <- system2(
  rscript,
  args = c(
    file.path(repo_root, "check_dds.R"),
    "--dds", dds_path,
    "--coef", coef,
    "--out", cli_out
  ),
  stdout = TRUE,
  stderr = TRUE
)
cli_exit <- attr(cli_status, "status")
if (is.null(cli_exit)) cli_exit <- 0L
assert_true(identical(as.integer(cli_exit), 0L), "CLI exits 0 on the issue #136 object")
assert_true(file.exists(file.path(cli_out, "affected_genes.csv")), "CLI writes affected_genes.csv")
assert_true(file.exists(file.path(cli_out, "summary.md")), "CLI writes summary.md")
cli_genes <- utils::read.csv(file.path(cli_out, "affected_genes.csv"), stringsAsFactors = FALSE)
expected_cols <- c(
  "gene_id", "baseMean", "padj", "mle_lfc", "default_lfc", "replaced_lfc", "ashr_lfc",
  "abs_diff_default_vs_replaced", "sign_flip_vs_mle", "sign_flip_vs_replaced",
  "crosses_lfc_threshold", "significant_padj", "material_change"
)
assert_true(identical(names(cli_genes), expected_cols), "CLI CSV has the expected columns")
assert_true(nrow(cli_genes) == length(refit), "CLI CSV contains every refit gene")
assert_true(sum(cli_genes$sign_flip_vs_mle) > 0L, "CLI CSV records default sign flips")
expected_cross <- !is.na(cli_genes$default_lfc) & !is.na(cli_genes$replaced_lfc) &
  ((abs(cli_genes$default_lfc) >= 1) != (abs(cli_genes$replaced_lfc) >= 1))
assert_true(
  identical(as.logical(cli_genes$crosses_lfc_threshold), expected_cross),
  "crosses_lfc_threshold marks genes whose default and replaceCounts LFCs fall on opposite sides of |LFC| = 1"
)
assert_true(any(expected_cross), "at least one refit gene crosses the LFC threshold between default and replaceCounts")
assert_true(any(!expected_cross), "at least one refit gene stays on the same side of the LFC threshold")
assert_true(
  any(abs(cli_genes$default_lfc) >= 1 & abs(cli_genes$replaced_lfc) >= 1 & !cli_genes$crosses_lfc_threshold),
  "a gene with both LFCs above the threshold is not marked as crossing it"
)
assert_true(identical(unname(tools::md5sum(dds_path)), md5_before), "CLI does not modify the input .rds")

small_path <- file.path(tmpdir, "small_dds.rds")
saveRDS(dds_small, small_path)
small_cli_out <- file.path(tmpdir, "small_cli")
small_cli <- system2(
  rscript,
  args = c(
    file.path(repo_root, "check_dds.R"),
    "--dds", small_path,
    "--out", small_cli_out
  ),
  stdout = TRUE,
  stderr = TRUE
)
small_exit <- attr(small_cli, "status")
if (is.null(small_exit)) small_exit <- 0L
assert_true(identical(as.integer(small_exit), 0L), "CLI exits 0 when no outlier replacement occurred")
assert_true(
  any(grepl("Not affected: no outlier replacement occurred in this DESeqDataSet", small_cli, fixed = TRUE)),
  "CLI prints the not-affected message"
)

cat("\n", passes, " passed, ", length(failures), " failed\n", sep = "")
if (length(failures) > 0L) {
  quit(save = "no", status = 1L)
}
quit(save = "no", status = 0L)
