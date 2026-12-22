# Rscript --vanilla run.R INPUT_DIR NEW_OUTPUT_DIR
options(stringsAsFactors = FALSE, warn = 1, digits = 14, scipen = 3)
invisible(Sys.setlocale("LC_COLLATE", "C"))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L || any(!nzchar(args))) {
  stop("Usage: Rscript --vanilla run.R INPUT_DIR NEW_OUTPUT_DIR")
}
packages <- c("data.table", "limma", "statmod", "fgsea", "BiocParallel", "fastmatch", "digest")
missing_packages <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Missing R packages: ", paste(missing_packages, collapse = ", "))
suppressPackageStartupMessages(library(data.table))
setDTthreads(2L)

canonical <- function(path) normalizePath(path, winslash = "/", mustWork = TRUE)
script <- canonical(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))
modules <- file.path(dirname(script), "R", c("inputs.R", "models.R", "peptides.R",
                                             "sets.R", "decisions.R"))
for (module in modules) source(module, encoding = "UTF-8")
cfg <- list(fold = 1.5, fdr = 0.05, minimum = 2L,
            min_size = 15L, max_size = 500L, seed = 20261221L)

# 输入只读。输出仅写入本次新建目录，逐表写完后再改名。
new_output <- function(dest, input) {
  if (file.exists(dest)) stop("Output path already exists")
  parent <- dirname(dest)
  while (!dir.exists(parent)) {
    if (basename(parent) %in% c(".", "..") || identical(parent, dirname(parent))) {
      stop("Invalid output path")
    }
    parent <- dirname(parent)
  }
  parent <- canonical(parent)
  if (.Platform$OS.type == "windows") {
    parent <- tolower(parent)
    input <- tolower(input)
  }
  if (parent == input || startsWith(parent, paste0(input, "/"))) {
    stop("Output must be outside the input directory")
  }
  if (!dir.create(dest, recursive = TRUE)) stop("Cannot create output directory")
  canonical(dest)
}

input <- canonical(args[1L])
if (!dir.exists(input)) stop("Expected an input directory")
out <- new_output(args[2L], input)
put <- function(x, name) {
  path <- file.path(out, name)
  temp <- paste0(path, ".part")
  stopifnot(basename(name) == name, !file.exists(path), !file.exists(temp))
  fwrite(x, temp, sep = "\t", quote = "auto", na = "NA", bom = TRUE,
         compress = if (endsWith(name, ".gz")) "gzip" else "none")
  stopifnot(file.rename(temp, path))
}
manifest <- function(files, role) {
  if (any(!file.exists(files) | dir.exists(files) | file.size(files) <= 0)) {
    stop("Missing or empty ", role, " file")
  }
  data.table(role = role, path = canonical(files), bytes = file.size(files),
             sha256 = vapply(files, function(f) digest::digest(file = f, algo = "sha256"),
                             character(1)))
}

run_analysis <- function() {
  files <- file.path(input, c("samples.tsv", "report.pg_matrix.tsv",
                               "report.pr_matrix.tsv", "reference.fasta"))
  gmt <- sort(list.files(file.path(input, "gmt"), pattern = "[.]gmt$", full.names = TRUE))
  if (!length(gmt)) stop("Provide at least one .gmt file under gmt/")
  put(rbind(manifest(c(files, gmt), "input"), manifest(c(script, modules), "code")),
      "input_manifest.tsv")
  put(as.data.table(cfg), "parameters.tsv")

  samples <- read_samples(files[1L])
  db <- read_database(files[4L])
  proteins <- read_proteins(files[2L], samples, db, put)
  models <- fit_models(proteins, samples, cfg, put)
  d <- peptide_support(files[3L], samples, proteins$factors, db, models$tested, put)
  d <- classify(d, nrow(proteins$rows), put)
  gsea <- analyse_sets(gmt, models, cfg, put)
  write_decisions(d, models$ranked, gsea, cfg, put)
}

logfile <- file(file.path(out, "run.log"), open = "wt", encoding = "UTF-8")
sink(logfile, split = TRUE)
sink(logfile, type = "message")
cat("BEGIN", format(Sys.time(), "%FT%T%z"), "\n", paste(commandArgs(FALSE), collapse = " "), "\n")
failed <- tryCatch({
  run_analysis()
  NULL
}, error = function(e) {
  message(conditionMessage(e), "\n", paste(deparse(conditionCall(e)), collapse = " "))
  e
})
print(sessionInfo())
cat(if (is.null(failed)) "SUCCESS" else "FAILED", format(Sys.time(), "%FT%T%z"), "\n")
sink(type = "message")
sink()
close(logfile)
put(manifest(list.files(out, full.names = TRUE), "output"), "output_manifest.tsv")
if (!is.null(failed)) stop(conditionMessage(failed), call. = FALSE)
