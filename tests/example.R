# Generate a completely synthetic two-group experiment for an offline smoke test.
# Usage: Rscript --vanilla tests/example.R NEW_INPUT_DIR [null]
args <- commandArgs(TRUE)
if (!length(args) || length(args) > 2L || (length(args) == 2L && args[2L] != "null"))
    stop("Expected NEW_INPUT_DIR and optionally 'null'")
dest <- args[1L]
if (file.exists(dest) || !dir.create(dest, recursive = TRUE)) stop("Use a new directory")
stopifnot(dir.create(file.path(dest, "gmt")))
set.seed(814)
write_tab <- function(x, file) {
    write.table(x, file.path(dest, file), sep = "\t", quote = FALSE,
                row.names = FALSE, na = "NA")
}
n <- 360L
k <- 8L
ids <- sprintf("unit%05d", seq_len(n))
symbols <- sprintf("feature%05d", sample.int(n))
samples <- data.frame(instrument = sprintf("channel%02d", seq_len(k)),
                      sample = sprintf("sample%02d", seq_len(k)),
                      group = rep(c("reference", "comparison"), k/2L),
                      minute = cumsum(runif(k, 12, 23)))
write_tab(samples, "samples.tsv")

# Effects are sampled at random and never used as acceptance criteria.
shift <- if (length(args) == 2L) numeric(n) else
    sample(c(-1.2, 0, 1.2), n, replace = TRUE, prob = c(0.1, 0.8, 0.1))
baseline <- runif(n, 16, 24)
log_values <- baseline + matrix(rnorm(n*k, sd = 0.14), n) +
    outer(shift, as.numeric(samples$group == "comparison"))
intensities <- 2^log_values
colnames(intensities) <- samples$instrument
pg <- data.frame(Protein.Group = ids, intensities, check.names = FALSE)
write_tab(pg, "report.pg_matrix.tsv")

alphabet <- strsplit("ACDEFGHKLMNPQRSTVWY", "", fixed = TRUE)[[1L]]
random_sequence <- function() paste(sample(alphabet, 12L, replace = TRUE), collapse = "")
pep <- replicate(2L*n, random_sequence())
stopifnot(!anyDuplicated(pep))
parent <- rep(seq_len(n), each = 2L)
signal <- intensities[parent, ] * 2^matrix(rnorm(2L*n*k, sd = 0.06), nrow = 2L*n)
pr <- data.frame(Protein.Group = ids[parent], Proteotypic = 1L,
                 Stripped.Sequence = pep, Modified.Sequence = paste0("_", pep, "_"),
                 Precursor.Charge = 2L, signal, check.names = FALSE)
write_tab(pr, "report.pr_matrix.tsv")
sequences <- paste0(pep[seq(1L, 2L*n, by = 2L)], pep[seq(2L, 2L*n, by = 2L)])
headers <- paste0(">sp|", ids, "|SYNTHETIC GN=", symbols)
writeLines(as.vector(rbind(headers, sequences)), file.path(dest, "reference.fasta"))

# Random memberships are independent of the generated abundance and effect.
sets <- vapply(seq_len(24L), function(j) {
    members <- sample(symbols, sample(20:55, 1L))
    paste(c(sprintf("collection_%03d", j), "synthetic", members), collapse = "\t")
}, "")
writeLines(sets, file.path(dest, "gmt", "01.gmt"))
cat("Synthetic input written to", dest, "\n")
