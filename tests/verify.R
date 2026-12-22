# No stored answers. Compare data-derived identities and calculations.
# Usage: Rscript --vanilla tests/verify.R INPUT_DIR OUTPUT_DIR
args <- commandArgs(TRUE)
if (length(args) != 2L) stop("Expected input and completed output directories")
read_tsv <- function(root, file, ids) {
    data.table::fread(file.path(root, file), data.table = FALSE, encoding = "UTF-8",
                      colClasses = list(character = ids), na.strings = c("", "NA"), check.names = FALSE)
}
samples <- read_tsv(args[1L], "samples.tsv", c("instrument", "sample", "group"))
samples <- samples[order(as.numeric(samples$minute)), ]
pg <- read_tsv(args[1L], "report.pg_matrix.tsv", "Protein.Group")
d <- read_tsv(args[2L], "decisions.tsv", "accession")
account <- read_tsv(args[2L], "row_accounting.tsv", "accession")
ids <- sub(";.*$", "", pg$Protein.Group)
mat <- as.matrix(pg[, samples$instrument, drop = FALSE])
mat[!is.finite(mat) | mat <= 0] <- NA_real_
comp <- samples$group == "comparison"
ref <- samples$group == "reference"
stopifnot(nrow(d) > 0L, all(comp | ref), any(comp), any(ref),
          length(ids) == nrow(account), !anyDuplicated(ids),
          !anyDuplicated(account$accession), setequal(ids, account$accession),
          !anyDuplicated(d$accession), setequal(account$accession[account$reason == "tested"], d$accession))
required <- c("accession", "effect", "threshold_p", "threshold_bh", "zero_p", "zero_bh",
              "primary", "n_reference", "n_comparison", "n_agree", "n_seq", "stable", "supported")
stopifnot(all(required %in% names(d)), !anyNA(d[, required]))
ix <- match(d$accession, ids)
log_raw <- log2(mat)
offset <- log2(colSums(mat, na.rm = TRUE))
centered <- sweep(log_raw[ix, , drop = FALSE], 2L, offset, "-")
difference <- rowMeans(centered[, comp, drop = FALSE], na.rm = TRUE) -
              rowMeans(centered[, ref, drop = FALSE], na.rm = TRUE)
agree <- function(a, b) isTRUE(all.equal(as.numeric(a), as.numeric(b), tolerance = 1e-8))
stopifnot(agree(difference, d$effect),
          all(d$n_reference == rowSums(is.finite(centered[, ref, drop = FALSE]))),
          all(d$n_comparison == rowSums(is.finite(centered[, comp, drop = FALSE]))),
          agree(p.adjust(d$threshold_p, method = "BH"), d$threshold_bh),
          agree(p.adjust(d$zero_p, method = "BH"), d$zero_bh),
          all(d$n_agree >= 0 & d$n_agree <= d$n_seq),
          all(!d$supported | d$primary), all(!d$stable | d$supported))
cat("Checked row accounting, effect estimates, BH adjustments and support invariants.\n")
