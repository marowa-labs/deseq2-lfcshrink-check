#!/usr/bin/env Rscript
# deseq2-lfcshrink-check
# Audit a saved DESeqDataSet for DESeq2 GitHub issue #136.
#
# CLI:
#   Rscript check_dds.R --dds path/to/dds.rds --coef condition_B_vs_A --out results/
#
# R:
#   source("check_dds.R")
#   check_dds(dds, coef = "condition_B_vs_A", out = "results/")

check_dds_repo_root <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) == 1L) {
    script_path <- sub("^--file=", "", file_arg)
    if (basename(script_path) == "check_dds.R" && file.exists(script_path)) {
      return(dirname(normalizePath(script_path)))
    }
  }

  if (sys.nframe() > 0L) {
    for (i in rev(seq_len(sys.nframe()))) {
      ofile <- sys.frame(i)$ofile
      if (!is.null(ofile) && nzchar(ofile) && basename(ofile) == "check_dds.R") {
        return(dirname(normalizePath(ofile)))
      }
    }
  }

  wd <- normalizePath(getwd(), mustWork = FALSE)
  candidates <- unique(c(wd, dirname(wd)))
  for (candidate in candidates) {
    if (file.exists(file.path(candidate, "check_dds.R")) &&
        file.exists(file.path(candidate, "R", "audit.R"))) {
      return(candidate)
    }
  }
  wd
}

.repo_root <- check_dds_repo_root()
source(file.path(.repo_root, "R", "audit.R"), local = FALSE)
source(file.path(.repo_root, "R", "cli.R"), local = FALSE)

.is_check_dds_cli <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) != 1L) return(FALSE)
  identical(basename(sub("^--file=", "", file_arg)), "check_dds.R")
}

if (.is_check_dds_cli()) {
  status <- run_cli()
  quit(save = "no", status = status)
}
