# 用短前缀找位置，再核对全长。分隔符保证匹配不会跨越蛋白边界。
# 同一条序列在一个蛋白内命中多处时只计一个归属。
owners_of <- function(peptides, db) {
  empty <- data.table(owners = integer(), unique_id = character(), sequence_il = character())
  if (!length(peptides)) return(empty)
  sizes <- nchar(peptides)
  k <- min(6L, sizes)
  bins <- split(seq_along(peptides), substr(peptides, 1L, k))
  prefixes <- names(bins)
  hits <- vector("list", ceiling(nrow(db) / 400L))
  for (block in seq_along(hits)) {
    rows <- seq.int((block-1L)*400L + 1L, min(nrow(db), block*400L))
    seqs <- db$sequence[rows]
    joined <- paste(seqs, collapse = "|")
    if (nchar(joined) < k) next
    starts <- c(1L, head(cumsum(nchar(seqs) + 1L), -1L) + 1L)
    sites <- seq_len(nchar(joined) - k + 1L)
    prefix <- substring(joined, sites, sites + k - 1L)
    bin <- fastmatch::fmatch(prefix, prefixes, nomatch = 0L)
    positions <- which(bin > 0L)
    if (!length(positions)) next
    candidates <- bins[bin[positions]]
    who <- unlist(candidates, use.names = FALSE)
    pos <- rep(positions, lengths(candidates))
    keep <- substring(joined, pos, pos + sizes[who] - 1L) == peptides[who]
    if (any(keep)) {
      hits[[block]] <- unique(data.table(
        peptide = who[keep], owner = rows[findInterval(pos[keep], starts)]
      ))
    }
  }
  hits <- rbindlist(hits)
  if (!nrow(hits)) return(empty)
  count <- hits[, .(owners = .N, unique_id = if (.N == 1L) db$accession[owner[1L]] else NA_character_),
                by = peptide]
  count[, sequence_il := peptides[peptide]]
  count[, peptide := NULL]
  count
}

peptide_support <- function(file, samples, factors, db, d, put) {
  keys <- samples$instrument
  fields <- c("Protein.Group", "Proteotypic", "Stripped.Sequence", "Modified.Sequence", "Precursor.Charge")
  pre <- read_matrix(file, keys, fields)
  pre[, vendor_line := .I + 1L]
  pre <- pre[Proteotypic == "1" & Protein.Group %chin% d[single == TRUE, accession]]
  precursor <- c("Protein.Group", "Modified.Sequence", "Precursor.Charge")
  if (anyNA(pre[, ..fields]) || anyDuplicated(pre[, ..precursor])) {
    stop("Incomplete or duplicated precursor identity")
  }
  pre[, common := rowSums(is.finite(as.matrix(.SD))) == length(keys), .SDcols = keys]
  pre[, sequence_il := chartr("I", "L", Stripped.Sequence)]
  eligible <- unique(pre[common == TRUE, sequence_il])
  if (!all(grepl("^[A-Z]+$", eligible))) stop("Invalid stripped peptide sequence")
  owners <- owners_of(eligible, db)
  idx <- match(pre$sequence_il, owners$sequence_il)
  pre[, ':='(owners = owners$owners[idx], unique_id = owners$unique_id[idx])]
  pre[, valid := common & !is.na(unique_id) & unique_id == Protein.Group & owners == 1L]
  pre[, reason := fcase(!common, "missing_in_precursor", is.na(owners), "no_match",
                        owners > 1L, "shared", valid, "kept", default = "other_accession")]
  put(pre[, .(Protein.Group, vendor_line, Stripped.Sequence, Modified.Sequence,
              Precursor.Charge, sequence_il, common, owners, unique_id, reason)],
      "precursor_audit.tsv.gz")

  # 修饰和电荷相同的前体须在所有样本可定量。按序列在每份样本内取前体中位数。
  summaries <- pre[valid == TRUE,
    c(list(lines = paste(vendor_line, collapse = ","), precursors = .N,
           original = paste(unique(Stripped.Sequence), collapse = ";")),
      lapply(.SD, median)),
    by = .(accession = Protein.Group, sequence_il), .SDcols = keys
  ]
  comparison <- samples$group == "comparison"
  y <- log2(t(t(as.matrix(summaries[, ..keys])) * factors))
  summaries[, pep_log2fc := rowMeans(y[, comparison, drop = FALSE]) -
                             rowMeans(y[, !comparison, drop = FALSE])]
  summaries[, same := sign(pep_log2fc) == sign(d$effect[match(accession, d$accession)])]
  stopifnot(!anyNA(summaries$same), all(is.finite(summaries$pep_log2fc)))
  put(summaries, "peptides.tsv.gz")
  support <- summaries[, .(n_seq = .N, n_agree = sum(same), median_peptide = median(pep_log2fc)),
                       by = accession]
  d[, ':='(n_seq = 0L, n_agree = 0L, median_peptide = NA_real_)]
  d[support, on = "accession", ':='(n_seq = i.n_seq, n_agree = i.n_agree,
                                      median_peptide = i.median_peptide)]
  d
}
