# Optional diagnostics. Plot all tested rows and all samples without label selection.
# Usage: Rscript --vanilla draw.R OUTPUT_DIR NEW_FILE.pdf
args <- commandArgs(TRUE)
if (length(args) != 2L || !dir.exists(args[1L]) || file.exists(args[2L]) ||
    !grepl("[.]pdf$", args[2L], ignore.case = TRUE)) {
    stop("Supply an analysis directory and a new PDF path")
}
read_result <- function(name, columns) {
    ids <- intersect(columns, c("accession", "sample"))
    classes <- if (length(ids)) list(character = ids) else NULL
    tab <- data.table::fread(file.path(args[1L], name), data.table = FALSE,
                            colClasses = classes, encoding = "UTF-8")
    stopifnot(nrow(tab) > 0L, all(columns %in% names(tab)), !anyNA(tab[, columns, drop = FALSE]))
    tab
}
v <- read_result("decisions.tsv", c("accession", "effect", "zero_p", "primary"))
s <- read_result("pca.tsv", c("sample", "group", "PC1", "PC2"))
var_pc <- read_result("pca_variance.tsv", c("PC", "share"))
stopifnot(!anyDuplicated(v$accession), all(is.finite(v$effect)),
          all(v$zero_p > 0 & v$zero_p <= 1), is.logical(v$primary),
          is.numeric(s$PC1), is.numeric(s$PC2), all(is.finite(s$PC1)), all(is.finite(s$PC2)),
          !anyDuplicated(s$sample), setequal(s$group, c("reference", "comparison")),
          !anyDuplicated(var_pc$PC), all(1:2 %in% var_pc$PC))
share <- var_pc$share[match(1:2, var_pc$PC)]
stopifnot(all(is.finite(share)), all(share >= 0 & share <= 1))
ink <- "#1F3443"
muted <- "#4A6271"
pal <- c("#156591", "#8296A2", "#B34423")
height <- -log10(v$zero_p)
category <- ifelse(v$primary, 2L + sign(v$effect), 2L)
ord <- order(v$primary)
extent <- max(abs(v$effect))
if (!is.finite(extent) || extent <= 0) extent <- 1
ymax <- max(1, height)
x_pad <- function(x) {
    m <- range(x)
    r <- diff(m)
    if (r == 0) r <- max(1, abs(m))
    m + c(-1, 1) * r * 0.1
}
panel <- function(x, y, title_text, note) {
    plot.new()
    plot.window(xlim = x, ylim = y, xaxs = "i", yaxs = "i")
    axis(1, col = muted, col.ticks = muted)
    axis(2, las = 1, col = muted, col.ticks = muted)
    mtext(title_text, 3, line = 3.25, adj = 0, font = 2, cex = 1.1)
    mtext(note, 3, line = 1.95, adj = 0, cex = 0.81, col = muted)
}
key <- function(labels, colours, marks) {
    u <- par("usr")
    legend(u[1], u[4] + 0.095 * (u[4] - u[3]), legend = labels, col = colours, pch = marks,
           xjust = 0, yjust = 0.5, horiz = TRUE, xpd = NA, bty = "n", cex = 0.8,
           x.intersp = 0.65, seg.len = 1)
}
draw <- function() {
    pdf(args[2L], width = 10.7, height = 4.5, pointsize = 11, useDingbats = FALSE)
    on.exit(dev.off())
    par(mfrow = c(1, 2), mar = c(4.4, 4.9, 5, 1.2), col = ink, col.axis = ink, fg = ink,
        family = "Helvetica", mgp = c(2.7, 0.55, 0), tcl = -0.28, cex.axis = 0.84)
    panel(x_pad(s$PC1), x_pad(s$PC2), "A   Sample profiles",
          sprintf("PCA of complete, tested rows  |  %d samples", nrow(s)))
    key(c("Reference", "Comparison"), pal[c(1, 3)], c(16, 17))
    group <- match(s$group, c("reference", "comparison"))
    points(s$PC1, s$PC2, pch = c(16, 17)[group], col = pal[c(1, 3)][group], cex = 1.28)
    mtext(sprintf("PC1 (%.1f%%)", 100 * share[1]), 1, 2.3)
    mtext(sprintf("PC2 (%.1f%%)", 100 * share[2]), 2, 3.35)
    panel(c(-1.06, 1.06) * extent, c(-0.032, 1.06) * ymax, "B   Protein group differences",
          sprintf("Colour by BH-adjusted TREAT decision  |  %d tested", nrow(v)))
    key(c("Lower", "Not selected", "Higher"), pal, 16)
    abline(v = 0, col = "#CAD6DC", lty = 3)
    abline(h = pretty(c(0, ymax)), col = "#E4EAED", lwd = 0.6)
    size <- min(0.95, max(0.26, 4.5 / nrow(v)^0.30))
    points(v$effect[ord], height[ord], pch = 16, cex = size,
           col = paste0(pal[category[ord]], ifelse(v$primary[ord], "B8", "65")))
    mtext("log2 fold change (comparison / reference)", 1, 2.3)
    mtext("-log10 raw P (moderated t vs. zero)", 2, 3.35)
}
draw()
