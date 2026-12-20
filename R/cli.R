# Base-R command-line interface for check_dds.R.

cli_usage <- function() {
  paste(
    "Usage:",
    "  Rscript check_dds.R --dds PATH [--coef NAME] [--out DIR] [options]",
    "",
    "Audit a saved DESeqDataSet for DESeq2 GitHub issue #136.",
    "",
    "Required:",
    "  --dds PATH                 Fitted DESeqDataSet saved with saveRDS()",
    "",
    "Options:",
    "  --coef NAME                Coefficient from resultsNames(dds).",
    "                             If omitted, the only non-intercept coefficient",
    "                             is used when exactly one exists.",
    "  --out DIR                  Output directory (default: results)",
    "  --type apeglm|normal       Shrinkage type to audit (default: apeglm)",
    "  --lfc-threshold NUMBER     Absolute LFC flag cutoff (default: 1)",
    "  --padj-threshold NUMBER    padj flag cutoff (default: 0.05)",
    "  --quiet                    Write files without printing the summary",
    "  --help                     Show this help",
    "  --version                  Show tool version",
    "",
    "The input .rds file is never modified.",
    sep = "\n"
  )
}

parse_cli_args <- function(args) {
  opts <- list(
    dds = NULL,
    coef = NULL,
    out = "results",
    type = "apeglm",
    lfc_threshold = 1,
    padj_threshold = 0.05,
    quiet = FALSE,
    help = FALSE,
    version = FALSE
  )

  if (length(args) == 0L) {
    opts$help <- TRUE
    return(opts)
  }

  i <- 1L
  while (i <= length(args)) {
    arg <- args[[i]]
    key <- arg
    value <- NULL
    if (grepl("^--[^=]+=", arg)) {
      key <- sub("=.*$", "", arg)
      value <- sub("^--[^=]+=", "", arg)
    }

    take_value <- function(name) {
      if (!is.null(value)) return(value)
      if (i >= length(args)) {
        stop("Option ", name, " requires a value.", call. = FALSE)
      }
      i <<- i + 1L
      args[[i]]
    }

    if (key %in% c("--help", "-h")) {
      opts$help <- TRUE
    } else if (identical(key, "--version")) {
      opts$version <- TRUE
    } else if (identical(key, "--quiet")) {
      opts$quiet <- TRUE
    } else if (identical(key, "--dds")) {
      opts$dds <- take_value("--dds")
    } else if (identical(key, "--coef")) {
      opts$coef <- take_value("--coef")
    } else if (identical(key, "--out")) {
      opts$out <- take_value("--out")
    } else if (identical(key, "--type")) {
      opts$type <- take_value("--type")
    } else if (identical(key, "--lfc-threshold")) {
      opts$lfc_threshold <- as.numeric(take_value("--lfc-threshold"))
    } else if (identical(key, "--padj-threshold")) {
      opts$padj_threshold <- as.numeric(take_value("--padj-threshold"))
    } else {
      stop("Unknown argument: ", arg, "\n\n", cli_usage(), call. = FALSE)
    }
    i <- i + 1L
  }

  if (!opts$help && !opts$version) {
    if (is.null(opts$dds) || !nzchar(opts$dds)) {
      stop("Missing required option --dds.\n\n", cli_usage(), call. = FALSE)
    }
    if (!opts$type %in% c("apeglm", "normal")) {
      stop("--type must be \"apeglm\" or \"normal\".", call. = FALSE)
    }
    if (is.na(opts$lfc_threshold)) {
      stop("--lfc-threshold must be numeric.", call. = FALSE)
    }
    if (is.na(opts$padj_threshold)) {
      stop("--padj-threshold must be numeric.", call. = FALSE)
    }
  }
  opts
}

run_cli <- function(args = commandArgs(trailingOnly = TRUE)) {
  status <- 0L
  tryCatch(
    {
      opts <- parse_cli_args(args)
      if (isTRUE(opts$help)) {
        cat(cli_usage(), "\n", sep = "")
        return(invisible(0L))
      }
      if (isTRUE(opts$version)) {
        cat(TOOL_NAME, " ", TOOL_VERSION, "\n", sep = "")
        return(invisible(0L))
      }
      check_dds(
        dds = opts$dds,
        coef = opts$coef,
        type = opts$type,
        out = opts$out,
        lfc_threshold = opts$lfc_threshold,
        padj_threshold = opts$padj_threshold,
        quiet = opts$quiet
      )
    },
    error = function(e) {
      message("Error: ", conditionMessage(e))
      status <<- 1L
    }
  )
  invisible(status)
}
