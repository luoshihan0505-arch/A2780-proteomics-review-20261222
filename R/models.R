# PCA 与样本相关只用完整受检行，保留模型外的描述性信息。
sample_qc <- function(y, samples, put) {
  n <- nrow(samples)
  scores <- matrix(NA_real_, n, 3L, dimnames = list(NULL, paste0("PC", 1:3)))
  correlations <- matrix(NA_real_, n, n, dimnames = list(samples$sample, samples$sample))
  variance <- data.table(PC = integer(), share = numeric())
  if (nrow(y)) {
    pc <- prcomp(t(y), center = TRUE, scale. = FALSE)
    cols <- seq_len(min(ncol(pc$x), ncol(scores)))
    scores[, cols] <- pc$x[, cols, drop = FALSE]
    v <- pc$sdev^2
    variance <- data.table(PC = seq_along(v), share = if (sum(v) > 0) v / sum(v) else NA_real_)
    if (nrow(y) > 1L) correlations <- cor(y)
  }
  put(cbind(samples[, .(sample, group)], as.data.table(scores)), "pca.tsv")
  put(variance, "pca_variance.tsv")
  put(cbind(samples[, .(sample)], as.data.table(correlations)), "correlation.tsv")
}

# 零效应与最小效应分别检验，各自在该模型的全体受检行上进行 BH 校正。
estimate <- function(y, design, fold) {
  fit <- limma::lmFit(y, design = design)
  zero <- limma::eBayes(fit, trend = TRUE, robust = TRUE)
  threshold <- limma::treat(fit, lfc = log2(fold), trend = TRUE, robust = TRUE)
  delta <- zero$coefficients[, "comparison"]
  err <- zero$stdev.unscaled[, "comparison"] * sqrt(zero$s2.post)
  width <- qt(0.975, df = zero$df.total) * err
  p0 <- zero$p.value[, "comparison"]
  prob <- threshold$p.value[, "comparison"]
  stopifnot(all(is.finite(c(delta, err, p0, prob))),
            identical(rownames(fit$coefficients), rownames(y)))
  data.table(
    accession = rownames(y), effect = unname(delta), ratio = 2^delta,
    avg = rowMeans(y, na.rm = TRUE), resid_df = fit$df.residual,
    moderated_df = zero$df.total, se = err, low = 2^(delta-width), high = 2^(delta+width),
    signed_t = zero$t[, "comparison"], zero_p = p0, zero_bh = p.adjust(p0, "BH"),
    threshold_p = prob, threshold_bh = p.adjust(prob, "BH"),
    rank_p = rank(prob, ties.method = "min"),
    rank_abs_effect = rank(-abs(delta), ties.method = "min")
  )
}

# 固定总量缩放，每次去掉一份，仅比较效应。范围不作置信区间。
omission_effects <- function(d, y, comparison, fold, put) {
  cc <- which(d$complete)
  omit <- matrix(NA_real_, length(cc), ncol(y),
                 dimnames = list(NULL, paste0("omit_", colnames(y))))
  d[, ':='(omit_min_ratio = NA_real_, omit_max_ratio = NA_real_, omit_min_aligned = NA_real_)]
  if (length(cc)) {
    for (i in seq_len(ncol(y))) {
      omit[, i] <- rowMeans(y[cc, setdiff(which(comparison), i), drop = FALSE]) -
                   rowMeans(y[cc, setdiff(which(!comparison), i), drop = FALSE])
    }
    d[cc, ':='(omit_min_ratio = 2^apply(omit, 1, min),
               omit_max_ratio = 2^apply(omit, 1, max),
               omit_min_aligned = 2^apply(omit * sign(effect), 1, min))]
  }
  put(cbind(d[cc, .(accession, gene)], as.data.table(omit)), "omission_log2.tsv")
  d[, leave_ok := complete & is.finite(omit_min_aligned) & omit_min_aligned > fold]
  d
}

fit_models <- function(proteins, samples, cfg, put) {
  comparison <- samples$group == "comparison"
  x <- proteins$raw
  y <- proteins$scaled
  rows <- proteins$rows
  rows[, ':='(n_reference = rowSums(is.finite(y[, !comparison, drop = FALSE])),
              n_comparison = rowSums(is.finite(y[, comparison, drop = FALSE])))]
  rows[, reason := fcase(
    exclude, "flagged",
    pmin(n_reference, n_comparison) >= cfg$minimum, "tested",
    pmin(n_reference, n_comparison) == 0L & pmax(n_reference, n_comparison) > 0L, "one_side",
    default = "sparse"
  )]
  put(rows[, .(source_row, group_id, accession, gene, n_reference, n_comparison, reason)],
      "row_accounting.tsv")
  put(rows[, .(n = .N), by = .(n_reference, n_comparison)], "detection.tsv")

  use <- which(rows$reason == "tested")
  if (!length(use)) stop("No protein groups meet the detection requirement")
  d <- rows[use]
  d[, complete := n_reference + n_comparison == nrow(samples)]
  y <- y[use, , drop = FALSE]
  raw <- x[use, , drop = FALSE]
  medians <- apply(x, 2, median, na.rm = TRUE)
  aligned <- sweep(raw, 2, medians - median(medians))
  grp <- as.numeric(comparison)
  design <- cbind(intercept = 1, comparison = grp)
  timed <- cbind(intercept = 1, minutes = samples$minute - mean(samples$minute), comparison = grp)
  if (qr(timed)$rank < ncol(timed)) stop("Cannot separate group and acquisition time")
  sample_qc(y[d$complete, , drop = FALSE], samples, put)

  models <- list(total = estimate(y, design, cfg$fold),
                 median = estimate(aligned, design, cfg$fold),
                 unscaled = estimate(raw, design, cfg$fold),
                 time = estimate(y, timed, cfg$fold))
  stopifnot(all(vapply(models, function(m) identical(m$accession, d$accession), logical(1))))
  long <- rbindlist(models, idcol = "normalization")
  put(long, "all_models.tsv.gz")
  counts <- long[, .(tested = .N, zero = sum(zero_bh < cfg$fdr),
                     zero_with_size = sum(zero_bh < cfg$fdr & abs(effect) >= log2(cfg$fold)),
                     threshold = sum(threshold_bh < cfg$fdr),
                     higher = sum(threshold_bh < cfg$fdr & effect > 0),
                     lower = sum(threshold_bh < cfg$fdr & effect < 0)), by = normalization]
  put(counts, "model_counts.tsv")

  d <- cbind(d, models$total[, !"accession"])
  d[, primary := threshold_bh < cfg$fdr]
  for (k in names(models)[-1L]) {
    d[, (paste0(k, c("_ratio", "_bh"))) := list(models[[k]]$ratio, models[[k]]$threshold_bh)]
  }
  d[, alt_ok := Reduce("&", lapply(models, function(m) {
    m$threshold_bh < cfg$fdr & sign(m$effect) == sign(d$effect)
  }))]
  d <- omission_effects(d, y, comparison, cfg$fold, put)

  # 同基因优先取检出多、平均强度高者，最后按登录号定序。全表带方向 t 用于富集。
  choices <- d[single & !is.na(gene) & nzchar(gene),
               .(accession, gene, n = n_reference + n_comparison, avg)]
  setorder(choices, gene, -n, -avg, accession)
  chosen <- choices[!duplicated(gene), accession]
  d[, representative := accession %chin% chosen]
  ranked <- d[representative == TRUE]
  setorder(ranked, -signed_t, gene)
  stopifnot(!anyDuplicated(ranked$gene), all(is.finite(ranked$signed_t)))
  put(d, "model_main.tsv")
  put(ranked[, .(gene, accession, signed_t, ratio, rank_p, zero_bh, threshold_bh, complete)],
      "ranking.tsv")
  list(tested = d, ranked = ranked, y = y, design = design)
}
