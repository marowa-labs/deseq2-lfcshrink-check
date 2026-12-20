# Core audit logic for deseq2-lfcshrink-check.
# Loaded by check_dds.R. Not intended to be run directly.

TOOL_NAME <- "deseq2-lfcshrink-check"
TOOL_VERSION <- "0.1.0"

pkg_version_or_na <- function(pkg) {
  if (requireNamespace(pkg, quietly = TRUE)) {
    as.character(utils::packageVersion(pkg))
  } else {
    NA_character_
  }
}

tool_versions <- function() {
  list(
    tool = TOOL_VERSION,
    r = paste(R.version$major, R.version$minor, sep = "."),
    deseq2 = pkg_version_or_na("DESeq2"),
    apeglm = pkg_version_or_na("apeglm"),
    ashr = pkg_version_or_na("ashr")
  )
}

require_deseq2 <- function() {
  if (!requireNamespace("DESeq2", quietly = TRUE)) {
    stop(
      "DESeq2 is required but is not installed. ",
      "Install it with BiocManager::install(\"DESeq2\").",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

# Deep-copy an S4 DESeqDataSet so later fits cannot mutate the caller's object.
copy_dds <- function(dds) {
  unserialize(serialize(dds, connection = NULL))
}

available_coefficients <- function(dds) {
  setdiff(DESeq2::resultsNames(dds), "Intercept")
}

format_coefficient_list <- function(dds) {
  coefs <- available_coefficients(dds)
  if (length(coefs) == 0L) {
    return("No non-intercept coefficients are available in resultsNames(dds).")
  }
  paste0(
    "Available coefficients (excluding Intercept):\n  ",
    paste(coefs, collapse = "\n  ")
  )
}

resolve_coef <- function(dds, coef = NULL, quiet = FALSE) {
  coefs <- available_coefficients(dds)
  if (length(coefs) == 0L) {
    stop(format_coefficient_list(dds), call. = FALSE)
  }

  omitted <- is.null(coef) ||
    (is.character(coef) && length(coef) == 1L && !nzchar(trimws(coef)))

  if (omitted) {
    if (length(coefs) == 1L) {
      if (!quiet) {
        message(
          "No coefficient supplied; using the only non-intercept coefficient: ",
          coefs
        )
      }
      return(coefs)
    }
    stop(
      "No coefficient supplied, and more than one non-intercept coefficient is available.\n",
      format_coefficient_list(dds),
      call. = FALSE
    )
  }

  if (is.numeric(coef)) {
    rn <- DESeq2::resultsNames(dds)
    if (length(coef) != 1L || is.na(coef) || coef != as.integer(coef) ||
        coef < 1L || coef > length(rn)) {
      stop(
        "Numeric coef is out of range for resultsNames(dds).\n",
        format_coefficient_list(dds),
        call. = FALSE
      )
    }
    name <- rn[[as.integer(coef)]]
    if (identical(name, "Intercept")) {
      stop(
        "coef refers to Intercept, which is not an audited contrast.\n",
        format_coefficient_list(dds),
        call. = FALSE
      )
    }
    return(name)
  }

  if (!is.character(coef) || length(coef) != 1L) {
    stop("coef must be a single coefficient name or index.", call. = FALSE)
  }

  coef <- trimws(coef)
  if (!coef %in% DESeq2::resultsNames(dds)) {
    stop(
      "Coefficient '", coef, "' is not in resultsNames(dds).\n",
      format_coefficient_list(dds),
      call. = FALSE
    )
  }
  if (identical(coef, "Intercept")) {
    stop(
      "Intercept cannot be used as the audited coefficient.\n",
      format_coefficient_list(dds),
      call. = FALSE
    )
  }
  coef
}

validate_dds <- function(dds) {
  if (!methods::is(dds, "DESeqDataSet")) {
    stop(
      "Input is not a DESeqDataSet. ",
      "Provide the object saved after DESeq(), typically with saveRDS().",
      call. = FALSE
    )
  }

  rn <- tryCatch(DESeq2::resultsNames(dds), error = function(e) character())
  dispersions_missing <- is.null(tryCatch(DESeq2::dispersions(dds), error = function(e) NULL))
  if (length(rn) == 0L || dispersions_missing) {
    stop(
      "DESeq() has not been run on this DESeqDataSet. ",
      "Run DESeq(dds) and save the fitted object before auditing.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

has_replace_counts <- function(dds) {
  "replaceCounts" %in% SummarizedExperiment::assayNames(dds)
}

refit_mask <- function(dds) {
  mc <- S4Vectors::mcols(dds)
  if ("replace" %in% names(mc)) {
    return(mc$replace %in% TRUE)
  }
  if (!has_replace_counts(dds)) {
    return(rep(FALSE, nrow(dds)))
  }
  original <- SummarizedExperiment::assay(dds, "counts")
  replaced <- SummarizedExperiment::assay(dds, "replaceCounts")
  rowSums(original != replaced) > 0
}

with_replaced_counts <- function(dds) {
  dds_r <- copy_dds(dds)
  DESeq2::counts(dds_r) <- SummarizedExperiment::assay(dds, "replaceCounts")
  dds_r
}

shrink_log2fc <- function(dds, coef, type) {
  dds_local <- copy_dds(dds)
  res <- suppressWarnings(
    DESeq2::lfcShrink(
      dds_local,
      coef = coef,
      type = type,
      quiet = TRUE
    )
  )
  as.numeric(res$log2FoldChange)
}

sign_flip <- function(a, b) {
  !is.na(a) & !is.na(b) & sign(a) != sign(b)
}

empty_gene_table <- function() {
  data.frame(
    gene_id = character(),
    baseMean = numeric(),
    padj = numeric(),
    mle_lfc = numeric(),
    default_lfc = numeric(),
    replaced_lfc = numeric(),
    ashr_lfc = numeric(),
    abs_diff_default_vs_replaced = numeric(),
    sign_flip_vs_mle = logical(),
    sign_flip_vs_replaced = logical(),
    crosses_lfc_threshold = logical(),
    significant_padj = logical(),
    material_change = logical(),
    stringsAsFactors = FALSE
  )
}

count_true <- function(x) {
  sum(x %in% TRUE)
}

max_abs_or_na <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) NA_real_ else max(abs(x))
}

fmt_num <- function(x, digits = 3) {
  if (length(x) == 0L || is.na(x)) return("NA")
  formatC(x, format = "f", digits = digits)
}

fmt_int <- function(x) {
  if (length(x) == 0L || is.na(x)) return("NA")
  format(as.integer(x), big.mark = ",", scientific = FALSE, trim = TRUE)
}

safe_other_type_flips <- function(dds, dds_replaced, coef, type, refit, mle) {
  out <- list(
    available = FALSE,
    default_flips = NA_integer_,
    replaced_flips = NA_integer_,
    note = NA_character_
  )
  if (identical(type, "apeglm") && !requireNamespace("apeglm", quietly = TRUE)) {
    out$note <- "apeglm is not installed"
    return(out)
  }
  fit <- tryCatch(
    {
      default_lfc <- shrink_log2fc(dds, coef, type)
      replaced_lfc <- shrink_log2fc(dds_replaced, coef, type)
      list(default_lfc = default_lfc, replaced_lfc = replaced_lfc)
    },
    error = function(e) e
  )
  if (inherits(fit, "error")) {
    out$note <- conditionMessage(fit)
    return(out)
  }
  out$available <- TRUE
  out$default_flips <- count_true(sign_flip(fit$default_lfc[refit], mle[refit]))
  out$replaced_flips <- count_true(sign_flip(fit$replaced_lfc[refit], mle[refit]))
  out
}

build_gene_table <- function(dds, coef, type, lfc_threshold, padj_threshold) {
  refit <- refit_mask(dds)
  res <- DESeq2::results(dds, name = coef)
  mle <- as.numeric(res$log2FoldChange)
  base_mean <- as.numeric(res$baseMean)
  padj <- as.numeric(res$padj)

  if (identical(type, "apeglm") && !requireNamespace("apeglm", quietly = TRUE)) {
    stop(
      "type = \"apeglm\" requires the Bioconductor package apeglm. ",
      "Install it with BiocManager::install(\"apeglm\"), or rerun with type = \"normal\".",
      call. = FALSE
    )
  }

  dds_replaced <- with_replaced_counts(dds)
  default_lfc <- shrink_log2fc(dds, coef, type)
  replaced_lfc <- shrink_log2fc(dds_replaced, coef, type)

  ashr_available <- requireNamespace("ashr", quietly = TRUE)
  if (ashr_available) {
    ashr_lfc <- shrink_log2fc(dds, coef, "ashr")
  } else {
    ashr_lfc <- rep(NA_real_, nrow(dds))
  }

  abs_diff <- abs(default_lfc - replaced_lfc)
  flip_mle <- sign_flip(default_lfc, mle)
  flip_replaced <- sign_flip(default_lfc, replaced_lfc)
  crosses <- !is.na(default_lfc) & !is.na(replaced_lfc) &
    ((abs(default_lfc) >= lfc_threshold) != (abs(replaced_lfc) >= lfc_threshold))
  significant <- !is.na(padj) & padj < padj_threshold
  material <- flip_replaced |
    (!is.na(abs_diff) & abs_diff >= lfc_threshold) |
    (significant & flip_mle)

  genes <- data.frame(
    gene_id = rownames(dds),
    baseMean = base_mean,
    padj = padj,
    mle_lfc = mle,
    default_lfc = default_lfc,
    replaced_lfc = replaced_lfc,
    ashr_lfc = ashr_lfc,
    abs_diff_default_vs_replaced = abs_diff,
    sign_flip_vs_mle = flip_mle,
    sign_flip_vs_replaced = flip_replaced,
    crosses_lfc_threshold = crosses,
    significant_padj = significant,
    material_change = material,
    stringsAsFactors = FALSE
  )

  non_refit <- !refit
  non_refit_max_diff <- if (any(non_refit)) {
    max_abs_or_na(default_lfc[non_refit] - replaced_lfc[non_refit])
  } else {
    NA_real_
  }

  other_type <- if (identical(type, "apeglm")) "normal" else "apeglm"
  other <- safe_other_type_flips(dds, dds_replaced, coef, other_type, refit, mle)

  list(
    genes_all = genes,
    genes_refit = genes[refit, , drop = FALSE],
    refit = refit,
    mle = mle,
    default_lfc = default_lfc,
    replaced_lfc = replaced_lfc,
    ashr_lfc = ashr_lfc,
    ashr_available = ashr_available,
    non_refit_max_diff = non_refit_max_diff,
    other_type = other_type,
    other = other
  )
}

sort_gene_table <- function(genes) {
  if (nrow(genes) == 0L) return(genes)
  ord <- order(
    !genes$material_change,
    !genes$sign_flip_vs_mle,
    -genes$abs_diff_default_vs_replaced,
    genes$gene_id
  )
  genes[ord, , drop = FALSE]
}

status_from_counts <- function(has_replacement, n_refit, n_flip_mle, n_material) {
  if (!has_replacement) return("not_affected")
  if (n_refit == 0L) return("replacement_no_refit")
  if (n_flip_mle == 0L && n_material == 0L) return("replacement_no_material_change")
  "affected"
}

headline_for_status <- function(status) {
  switch(
    status,
    not_affected = "Not affected: no outlier replacement occurred in this DESeqDataSet",
    replacement_no_refit = "Outlier replacement is recorded, but no genes are marked as refit",
    replacement_no_material_change = "Outlier replacement occurred; default shrinkage shows no sign flips or material LFC changes on refit genes",
    affected = "Outlier replacement occurred; default lfcShrink differs from the replacement-consistent fit on refit genes",
    "Audit complete"
  )
}

render_stdout_summary <- function(result) {
  v <- result$versions
  lines <- c(
    paste0(TOOL_NAME, " ", TOOL_VERSION),
    strrep("-", 72),
    paste0("Verdict:              ", result$headline),
    paste0("Input:                ", if (is.null(result$input)) "(DESeqDataSet in memory)" else result$input),
    paste0("R / DESeq2:           ", v$r, " / ", v$deseq2),
    paste0("apeglm / ashr:        ", v$apeglm, " / ", ifelse(is.na(v$ashr), "not installed", v$ashr)),
    paste0("Coefficient:          ", ifelse(is.null(result$coef), "NA", result$coef)),
    paste0("Shrinkage type:       ", result$type),
    paste0("Genes / samples:      ", fmt_int(result$n_genes), " / ", fmt_int(result$n_samples)),
    paste0("replaceCounts assay:  ", if (result$has_replace_counts) "present" else "absent"),
    paste0("Refit genes:          ", fmt_int(result$n_refit)),
    paste0("Sign flips vs MLE:    ", fmt_int(result$n_sign_flip_vs_mle),
           " default; ", fmt_int(result$n_sign_flip_replaced_vs_mle), " on replaceCounts"),
    paste0("Sign flips vs replaced LFC: ", fmt_int(result$n_sign_flip_vs_replaced)),
    paste0("Material changes:     ", fmt_int(result$n_material)),
    paste0("Max |default - replaced| on refit genes: ", fmt_num(result$max_abs_diff_refit, 3)),
    paste0("Max |default - replaced| on other genes: ", fmt_num(result$non_refit_max_diff, 6))
  )

  if (!is.null(result$other) && isTRUE(result$other$available)) {
    lines <- c(
      lines,
      paste0(
        "Also checked type = ", result$other_type, ": ",
        fmt_int(result$other$default_flips), " default sign flips vs MLE; ",
        fmt_int(result$other$replaced_flips), " on replaceCounts"
      )
    )
  } else if (!is.null(result$other) && !is.na(result$other$note)) {
    lines <- c(lines, paste0("Also checked type = ", result$other_type, ": ", result$other$note))
  }

  if (!isTRUE(result$ashr_available) && result$has_replace_counts) {
    lines <- c(lines, "ashr comparison:      skipped (ashr is not installed)")
  } else if (isTRUE(result$ashr_available) && result$has_replace_counts) {
    lines <- c(
      lines,
      paste0(
        "ashr sign flips vs MLE on refit genes: ",
        fmt_int(result$n_sign_flip_ashr_vs_mle)
      )
    )
  }

  if (!is.null(result$outputs)) {
    lines <- c(
      lines,
      paste0("Wrote:                ", result$outputs$csv),
      paste0("Wrote:                ", result$outputs$summary)
    )
  }
  paste(lines, collapse = "\n")
}

render_markdown_summary <- function(result) {
  v <- result$versions
  genes <- result$genes
  top_n <- min(10L, nrow(genes))

  top_block <- if (top_n == 0L) {
    "No refit genes to list."
  } else {
    top <- genes[seq_len(top_n), , drop = FALSE]
    header <- "| gene | baseMean | padj | MLE | default | replaceCounts | ashr | sign flip vs MLE |"
    sep <- "|---|---:|---:|---:|---:|---:|---:|---|"
    rows <- apply(top, 1, function(row) {
      paste0(
        "| ", row[["gene_id"]],
        " | ", fmt_num(as.numeric(row[["baseMean"]]), 1),
        " | ", fmt_num(as.numeric(row[["padj"]]), 4),
        " | ", fmt_num(as.numeric(row[["mle_lfc"]]), 2),
        " | ", fmt_num(as.numeric(row[["default_lfc"]]), 2),
        " | ", fmt_num(as.numeric(row[["replaced_lfc"]]), 2),
        " | ", fmt_num(as.numeric(row[["ashr_lfc"]]), 2),
        " | ", row[["sign_flip_vs_mle"]],
        " |"
      )
    })
    paste(c(header, sep, rows), collapse = "\n")
  }

  other_line <- if (!is.null(result$other) && isTRUE(result$other$available)) {
    paste0(
      "- Also checked `type = \"", result$other_type, "\"`: ",
      result$other$default_flips, " default sign flips versus the MLE; ",
      result$other$replaced_flips, " after substituting `replaceCounts`."
    )
  } else if (!is.null(result$other) && !is.na(result$other$note)) {
    paste0("- `type = \"", result$other_type, "\"` was not fully checked: ", result$other$note)
  } else {
    NULL
  }

  ashr_line <- if (!result$has_replace_counts) {
    NULL
  } else if (!isTRUE(result$ashr_available)) {
    "- `ashr` is not installed, so the ashr comparison was skipped. `ashr` shrinks the refit MLE and standard error and does not re-read the count matrix."
  } else {
    paste0(
      "- `lfcShrink(..., type = \"ashr\")` sign flips versus the MLE on refit genes: ",
      result$n_sign_flip_ashr_vs_mle, "."
    )
  }

  advice <- if (identical(result$status, "not_affected")) {
    paste(
      "This object has no `replaceCounts` assay, so DESeq2 did not replace outliers",
      "during `DESeq()`. The issue #136 count mismatch does not apply to this fit."
    )
  } else if (identical(result$status, "affected")) {
    paste(
      "For the genes listed in `affected_genes.csv`, the default `lfcShrink()` result",
      "was computed from the original counts, while the MLE, dispersion, and p-values",
      "come from the outlier-replaced fit. Re-running `lfcShrink()` after assigning",
      "`counts(dds) <- assay(dds, \"replaceCounts\")` on a copy of the object makes the",
      "shrunken fold changes consistent with that replaced fit. Newer DESeq2 releases",
      "that add an opt-in `useReplaced = TRUE` argument can request the same",
      "replacement-consistent fit; default behavior remains unchanged.",
      "`type = \"ashr\"` does not use the count matrix and is the appropriate comparison",
      "when only the refit MLE and standard error should be shrunk."
    )
  } else {
    paste(
      "Outlier replacement is recorded on this object. Review `affected_genes.csv`",
      "before relying on default `apeglm` or `normal` shrunken fold changes for",
      "refit genes."
    )
  }

  c(
    paste0("# ", TOOL_NAME, " summary"),
    "",
    paste0("**", result$headline, "**"),
    "",
    "This audit checks whether default `lfcShrink()` fold changes on a saved `DESeqDataSet` match the outlier-replaced fit described in [DESeq2 issue #136](https://github.com/thelovelab/DESeq2/issues/136). The input object and `.rds` file are not modified.",
    "",
    "## Dataset",
    "",
    paste0("- Input: ", if (is.null(result$input)) "DESeqDataSet in memory" else paste0("`", result$input, "`")),
    paste0("- Genes: ", result$n_genes),
    paste0("- Samples: ", result$n_samples),
    paste0("- Coefficient: ", if (is.null(result$coef)) "NA" else paste0("`", result$coef, "`")),
    paste0("- Shrinkage type audited: `", result$type, "`"),
    paste0("- LFC threshold for flags: ", result$lfc_threshold),
    paste0("- padj threshold for flags: ", result$padj_threshold),
    paste0("- `replaceCounts` assay: ", if (result$has_replace_counts) "present" else "absent"),
    paste0("- Genes marked refit (`mcols(dds)$replace`): ", result$n_refit),
    "",
    "## Comparison on refit genes",
    "",
    paste0("- Default `lfcShrink` sign flips versus the refit MLE: ", result$n_sign_flip_vs_mle),
    paste0("- Same comparison after substituting `replaceCounts`: ", result$n_sign_flip_replaced_vs_mle),
    paste0("- Default LFC sign flips versus the replacement-consistent LFC: ", result$n_sign_flip_vs_replaced),
    paste0("- Material changes: ", result$n_material),
    paste0("- Maximum absolute LFC difference, default versus `replaceCounts`, refit genes: ", fmt_num(result$max_abs_diff_refit, 3)),
    paste0("- Maximum absolute LFC difference on genes that were not refit: ", fmt_num(result$non_refit_max_diff, 6)),
    other_line,
    ashr_line,
    "",
    "## What the flags mean",
    "",
    paste0("- `sign_flip_vs_mle`: default shrunken LFC and the refit MLE have opposite signs."),
    paste0("- `sign_flip_vs_replaced`: default shrunken LFC and the `replaceCounts` shrunken LFC have opposite signs."),
    paste0("- `crosses_lfc_threshold`: `default_lfc` and `replaced_lfc` fall on opposite sides of the absolute LFC threshold ", result$lfc_threshold, "."),
    paste0("- `significant_padj`: refit Wald `padj` is below ", result$padj_threshold, "."),
    paste0("- `material_change`: a sign flip versus `replaceCounts`, an absolute LFC difference of at least ", result$lfc_threshold, ", or a significant gene whose default shrunken LFC has the opposite sign from the MLE."),
    "",
    "## Largest refit-gene differences",
    "",
    top_block,
    "",
    "## Interpretation",
    "",
    advice,
    "",
    "## Software",
    "",
    paste0("- ", TOOL_NAME, " ", v$tool),
    paste0("- R ", v$r),
    paste0("- DESeq2 ", v$deseq2),
    paste0("- apeglm ", v$apeglm),
    paste0("- ashr ", ifelse(is.na(v$ashr), "not installed", v$ashr)),
    "",
    "Issue #136 was reported by Jaret Arnold (`@musharna`). DESeq2 maintainers documented the default count provenance and later added `useReplaced`."
  )
}

write_audit_outputs <- function(result, out) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  csv_path <- file.path(out, "affected_genes.csv")
  summary_path <- file.path(out, "summary.md")
  utils::write.csv(result$genes, csv_path, row.names = FALSE, na = "")
  writeLines(render_markdown_summary(result), summary_path, useBytes = TRUE)
  list(csv = normalizePath(csv_path), summary = normalizePath(summary_path))
}

#' Audit a DESeqDataSet for DESeq2 issue #136
#'
#' Compares default lfcShrink() fold changes with the replacement-consistent
#' fit. The input object is not modified.
#'
#' @param dds A fitted DESeqDataSet, or a path to an .rds file containing one.
#' @param coef Coefficient name or index. If omitted, the only non-intercept
#'   coefficient is used when exactly one exists.
#' @param type Shrinkage type to audit: "apeglm" (default) or "normal".
#' @param out Optional output directory for affected_genes.csv and summary.md.
#' @param lfc_threshold Absolute LFC cutoff used by crosses_lfc_threshold and
#'   material_change. Default 1.
#' @param padj_threshold padj cutoff used by significant_padj. Default 0.05.
#' @param quiet If TRUE, do not print the summary.
#' @return A list with status, counts, the refit-gene table, and output paths.
check_dds <- function(dds,
                      coef = NULL,
                      type = c("apeglm", "normal"),
                      out = NULL,
                      lfc_threshold = 1,
                      padj_threshold = 0.05,
                      quiet = FALSE) {
  require_deseq2()
  type <- match.arg(type)

  if (!is.numeric(lfc_threshold) || length(lfc_threshold) != 1L ||
      is.na(lfc_threshold) || lfc_threshold < 0) {
    stop("lfc_threshold must be a single non-negative number.", call. = FALSE)
  }
  if (!is.numeric(padj_threshold) || length(padj_threshold) != 1L ||
      is.na(padj_threshold) || padj_threshold <= 0 || padj_threshold > 1) {
    stop("padj_threshold must be a single number in (0, 1].", call. = FALSE)
  }

  input_path <- NULL
  if (is.character(dds) && length(dds) == 1L) {
    input_path <- dds
    if (!file.exists(input_path)) {
      stop("RDS file not found: ", input_path, call. = FALSE)
    }
    dds <- tryCatch(
      readRDS(input_path),
      error = function(e) {
        stop("Could not read RDS file '", input_path, "': ", conditionMessage(e), call. = FALSE)
      }
    )
  }

  validate_dds(dds)
  coef <- resolve_coef(dds, coef, quiet = quiet)

  # Snapshot caller state so we can assert the audit did not mutate it.
  counts_before <- SummarizedExperiment::assay(dds, "counts")
  mcols_before <- names(S4Vectors::mcols(dds))

  versions <- tool_versions()
  has_replacement <- has_replace_counts(dds)
  refit <- refit_mask(dds)
  n_refit <- sum(refit)

  result <- list(
    status = "not_affected",
    headline = headline_for_status("not_affected"),
    input = input_path,
    coef = coef,
    type = type,
    lfc_threshold = lfc_threshold,
    padj_threshold = padj_threshold,
    n_genes = nrow(dds),
    n_samples = ncol(dds),
    has_replace_counts = has_replacement,
    n_refit = n_refit,
    n_sign_flip_vs_mle = 0L,
    n_sign_flip_replaced_vs_mle = 0L,
    n_sign_flip_vs_replaced = 0L,
    n_sign_flip_ashr_vs_mle = NA_integer_,
    n_material = 0L,
    max_abs_diff_refit = NA_real_,
    non_refit_max_diff = NA_real_,
    ashr_available = requireNamespace("ashr", quietly = TRUE),
    other_type = if (identical(type, "apeglm")) "normal" else "apeglm",
    other = NULL,
    genes = empty_gene_table(),
    versions = versions,
    outputs = NULL
  )

  if (!has_replacement) {
    result$status <- "not_affected"
    result$headline <- headline_for_status(result$status)
  } else {
    if (!quiet && !result$ashr_available) {
      message(
        "Note: ashr is not installed; ashr_lfc will be NA. ",
        "Install it with install.packages(\"ashr\") to include that comparison."
      )
    }

    built <- build_gene_table(dds, coef, type, lfc_threshold, padj_threshold)
    genes <- sort_gene_table(built$genes_refit)
    result$genes <- genes
    result$ashr_available <- built$ashr_available
    result$non_refit_max_diff <- built$non_refit_max_diff
    result$other_type <- built$other_type
    result$other <- built$other
    result$n_refit <- nrow(genes)
    result$n_sign_flip_vs_mle <- count_true(genes$sign_flip_vs_mle)
    result$n_sign_flip_vs_replaced <- count_true(genes$sign_flip_vs_replaced)
    result$n_material <- count_true(genes$material_change)
    result$max_abs_diff_refit <- if (nrow(genes) == 0L) {
      NA_real_
    } else {
      max_abs_or_na(genes$abs_diff_default_vs_replaced)
    }
    result$n_sign_flip_replaced_vs_mle <- count_true(
      sign_flip(built$replaced_lfc[built$refit], built$mle[built$refit])
    )
    if (built$ashr_available) {
      result$n_sign_flip_ashr_vs_mle <- count_true(
        sign_flip(built$ashr_lfc[built$refit], built$mle[built$refit])
      )
    }
    result$status <- status_from_counts(
      TRUE,
      result$n_refit,
      result$n_sign_flip_vs_mle,
      result$n_material
    )
    result$headline <- headline_for_status(result$status)
  }

  counts_after <- SummarizedExperiment::assay(dds, "counts")
  mcols_after <- names(S4Vectors::mcols(dds))
  if (!identical(counts_before, counts_after) || !identical(mcols_before, mcols_after)) {
    stop("Internal error: the audit mutated the input DESeqDataSet.", call. = FALSE)
  }

  if (!is.null(out)) {
    if (!is.character(out) || length(out) != 1L || !nzchar(out)) {
      stop("out must be a single output directory path.", call. = FALSE)
    }
    result$outputs <- write_audit_outputs(result, out)
  }

  if (!quiet) {
    cat(render_stdout_summary(result), "\n", sep = "")
  }

  invisible(result)
}
