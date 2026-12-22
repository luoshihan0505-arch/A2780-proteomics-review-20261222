# 入围只取决于该蛋白的定量、肽段和敏感性分析。两个方向使用相同条件。
classify <- function(d, n_input, put) {
  d[, supported := primary & complete & single & n_agree >= 2L & 2L * n_agree > n_seq]
  d[, stable := supported & alt_ok & leave_ok]
  d[, first_stop := fcase(
    !primary, "TREAT", !complete, "incomplete", !single, "multiple_accessions",
    !supported, "peptide_support", !alt_ok, "other_model", !leave_ok, "omission",
    default = "stable"
  )]
  counts <- c(input = n_input, tested = nrow(d), treat = sum(d$primary),
              complete_single = sum(d$primary & d$complete & d$single),
              supported = sum(d$supported), alternate = sum(d$supported & d$alt_ok),
              stable = sum(d$stable))
  put(data.table(step = names(counts), n = unname(counts)), "flow.tsv")
  d
}

# 前缘只作为全域功能注释。保留方向不一致的成员，计数仅纳入同向成员。
write_decisions <- function(d, ranked, gsea, cfg, put) {
  sig <- gsea[!is.na(bh) & bh < cfg$fdr & lead_n > 0L]
  edges <- data.table(
    pathway = rep(sig$pathway, sig$lead_n),
    gene = as.character(unlist(strsplit(sig$lead, ";", fixed = TRUE), use.names = FALSE)),
    NES = rep(sig$NES, sig$lead_n)
  )
  edges[, accession := ranked$accession[match(gene, ranked$gene)]]
  edges[, consistent := sign(NES) == sign(d$effect[match(accession, d$accession)])]
  stopifnot(!anyNA(edges$accession), !anyDuplicated(edges[, .(pathway, gene)]))
  put(edges, "significant_leading_edges.tsv.gz")
  frequency <- edges[consistent == TRUE, .N, by = accession]
  d[, all_sig_edges := 0L]
  d[frequency, on = "accession", all_sig_edges := i.N]
  d[, any_edge := stable & all_sig_edges > 0L]
  setorder(d, threshold_p, accession)
  results <- d[, .(
    gene, accession, group_id, n_reference, n_comparison, ratio, low, high,
    effect, signed_t, rank_p, rank_abs_effect, threshold_p, threshold_bh, zero_p, zero_bh,
    primary, single, complete, representative, n_seq, n_agree, supported,
    median_ratio, unscaled_ratio, time_ratio, median_bh, unscaled_bh, time_bh, alt_ok,
    omit_min_ratio, omit_max_ratio, leave_ok, stable, all_sig_edges, any_edge,
    first_stop, source_row
  )]
  put(results, "decisions.tsv")
  put(results[stable == TRUE], "stable.tsv")
}
