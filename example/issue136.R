#!/usr/bin/env Rscript
# Reproduce the 8-vs-8 example from https://github.com/thelovelab/DESeq2/issues/136
# and audit the saved DESeqDataSet with check_dds.R.

example_repo_root <- function() {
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

repo_root <- example_repo_root()
source(file.path(repo_root, "check_dds.R"))

if (!requireNamespace("DESeq2", quietly = TRUE)) {
  stop("DESeq2 is required to run the issue #136 example.", call. = FALSE)
}

suppressPackageStartupMessages(library(DESeq2))

# Exact construction from the issue report.
set.seed(7)
dds <- makeExampleDESeqDataSet(n = 2000, m = 16, betaSD = 1) # 8 vs 8
idx <- sample(nrow(dds), 60)
cnt <- counts(dds)
cnt[cbind(idx, sample(ncol(dds), 60, replace = TRUE))] <- 5000L
counts(dds) <- cnt
dds <- DESeq(dds, quiet = TRUE)

out_dir <- Sys.getenv("DESEQ2_LFCSHRINK_CHECK_OUT", unset = "")
if (!nzchar(out_dir)) {
  out_dir <- file.path(tempdir(), "deseq2-lfcshrink-check-issue136")
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

dds_path <- file.path(out_dir, "dds.rds")
saveRDS(dds, dds_path)

rep_genes <- which(mcols(dds)$replace %in% TRUE)
coef <- "condition_B_vs_A"
mle <- results(dds, name = coef)$log2FoldChange

dds_replaced <- dds
counts(dds_replaced) <- assay(dds, "replaceCounts")

count_flips <- function(type, object) {
  lfc <- lfcShrink(object, coef = coef, type = type, quiet = TRUE)$log2FoldChange
  c(
    sign_flips = sum(sign(lfc[rep_genes]) != sign(mle[rep_genes])),
    max_abs = max(abs(lfc[rep_genes]))
  )
}

direct <- rbind(
  apeglm = count_flips("apeglm", dds),
  apeglm_replaced = count_flips("apeglm", dds_replaced),
  normal = count_flips("normal", dds),
  normal_replaced = count_flips("normal", dds_replaced)
)

cat("Issue #136 direct reproduction\n")
cat("Refit genes:", length(rep_genes), "\n")
print(direct)
cat("\n")

cli_out <- file.path(out_dir, "audit")
rscript <- file.path(R.home("bin"), "Rscript")
cli_status <- system2(
  rscript,
  args = c(
    file.path(repo_root, "check_dds.R"),
    "--dds", dds_path,
    "--coef", coef,
    "--out", cli_out,
    "--type", "apeglm"
  )
)
if (!identical(as.integer(cli_status), 0L)) {
  stop("check_dds.R exited with status ", cli_status, call. = FALSE)
}

summary_path <- file.path(cli_out, "summary.md")
csv_path <- file.path(cli_out, "affected_genes.csv")
if (!file.exists(summary_path) || !file.exists(csv_path)) {
  stop("Expected audit outputs were not written.", call. = FALSE)
}

cat("\n----- summary.md -----\n")
cat(paste(readLines(summary_path, warn = FALSE), collapse = "\n"), "\n", sep = "")

genes <- utils::read.csv(csv_path, stringsAsFactors = FALSE)
cat("\nRefit genes written to CSV:", nrow(genes), "\n")
cat("Default apeglm sign flips vs MLE:", sum(genes$sign_flip_vs_mle), "\n")
cat("Default apeglm sign flips vs replaceCounts:", sum(genes$sign_flip_vs_replaced), "\n")

normal_audit <- check_dds(
  dds,
  coef = coef,
  type = "normal",
  out = file.path(out_dir, "audit_normal"),
  quiet = TRUE
)
cat("Default normal sign flips vs MLE:", normal_audit$n_sign_flip_vs_mle, "\n")
cat("replaceCounts normal sign flips vs MLE:", normal_audit$n_sign_flip_replaced_vs_mle, "\n")

if (length(rep_genes) < 1L) {
  stop("Expected outlier replacement to refit at least one gene.", call. = FALSE)
}
if (direct["apeglm", "sign_flips"] < 1L || direct["normal", "sign_flips"] < 1L) {
  stop("Expected default apeglm and normal to flip at least one refit gene.", call. = FALSE)
}
if (direct["apeglm_replaced", "sign_flips"] != 0L ||
    direct["normal_replaced", "sign_flips"] != 0L) {
  stop("Expected replaceCounts to eliminate sign flips.", call. = FALSE)
}

cat("\nExample dds saved to:", normalizePath(dds_path), "\n")
cat("Audit outputs saved to:", normalizePath(cli_out), "\n")
