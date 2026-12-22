# 样本身份和组别均由样本表提供。每行作为一个独立观测，独立性须从实验记录核实。
read_samples <- function(file) {
  s <- fread(file = file, encoding = "UTF-8", colClasses = "character", na.strings = "")
  fields <- c("instrument", "sample", "group", "minute")
  if (anyDuplicated(names(s)) || !all(fields %in% names(s))) {
    stop("Required sample columns: ", paste(fields, collapse = ", "))
  }
  s <- s[, ..fields]
  if (anyNA(s) || any(vapply(s, function(x) any(x != trimws(x) | !nzchar(x)), logical(1)))) {
    stop("Missing, blank or untrimmed sample fields")
  }
  if (anyDuplicated(s$instrument) || anyDuplicated(s$sample)) {
    stop("Expected one distinct instrument and one distinct sample per observation")
  }
  if (!setequal(s$group, c("reference", "comparison")) || min(table(s$group)) < 3L) {
    stop("Need at least three samples in each of reference and comparison")
  }
  s[, minute := as.numeric(minute)]
  if (any(!is.finite(s$minute)) || anyDuplicated(s$minute)) {
    stop("Expected distinct finite acquisition times in minutes")
  }
  setorder(s, minute)
  s
}

read_database <- function(file) {
  lines <- readLines(file, encoding = "UTF-8", warn = FALSE)
  lines <- lines[nzchar(lines)]
  header <- startsWith(lines, ">")
  ids <- lines[header]
  if (!length(ids) || !header[1L] || !all(grepl("^>sp[|][^| ]+[|]", ids))) {
    stop("Expected Swiss-Prot FASTA headers")
  }
  acc <- sub("^>sp[|]([^|]+)[|].*$", "\\1", ids)
  if (anyDuplicated(acc)) stop("Duplicate FASTA accessions")
  genes <- ifelse(grepl(" GN=", ids), sub("^.* GN=([^ ]+).*$", "\\1", ids), NA_character_)
  entries <- split(lines[!header], cumsum(header)[!header])
  seqs <- vapply(entries, paste0, character(1), collapse = "", USE.NAMES = FALSE)
  if (length(seqs) != length(ids) || any(!grepl("^[A-Z]+$", seqs))) {
    stop("Missing or invalid amino acid sequence")
  }
  data.table(accession = acc, gene = genes, sequence = chartr("I", "L", seqs))
}

# 矩阵可按任意列序提供，但样本表须精确覆盖定量列。
read_matrix <- function(file, keys, metadata) {
  x <- fread(file = file, encoding = "UTF-8", na.strings = c("", "NA"),
             colClasses = list(character = metadata))
  expected <- c(metadata, keys)
  if (anyDuplicated(names(x)) || anyDuplicated(expected) || !setequal(names(x), expected)) {
    stop("Matrix columns do not match metadata and instruments in ", basename(file))
  }
  if (anyNA(x$Protein.Group) || any(!nzchar(x$Protein.Group))) stop("Missing protein group")
  for (key in keys) {
    values <- x[[key]]
    if (!is.numeric(values) && !all(is.na(values))) stop("Non-numeric intensities in ", key)
    values <- as.numeric(values)
    values[!is.finite(values) | values <= 0] <- NA_real_
    set(x, j = key, value = values)
  }
  x
}

read_proteins <- function(file, samples, db, put) {
  keys <- samples$instrument
  pg <- read_matrix(file, keys, "Protein.Group")
  acc <- sub(";.*$", "", pg$Protein.Group)
  if (anyDuplicated(acc) || any(!nzchar(acc))) stop("Missing or repeated first accession")
  idx <- match(acc, db$accession)
  rows <- data.table(
    source_row = seq_len(nrow(pg)) + 1L, group_id = pg$Protein.Group,
    accession = acc, gene = db$gene[idx],
    single = !grepl(";", pg$Protein.Group, fixed = TRUE), in_fasta = !is.na(idx),
    exclude = grepl("(^|;)(REV_|CON_|DECOY_|CONTAMINANT|REVERSE)", pg$Protein.Group,
                    ignore.case = TRUE)
  )
  if (any(!rows$in_fasta & !rows$exclude)) stop("Unflagged accession absent from FASTA")

  # 全表按列总量对齐，再做检出过滤。未检出值保留为 NA。
  raw <- as.matrix(pg[, ..keys])
  dimnames(raw) <- list(acc, samples$sample)
  total <- colSums(raw, na.rm = TRUE)
  if (any(!is.finite(total) | total <= 0)) stop("No usable total for at least one sample")
  factors <- as.numeric(max(total) / total)
  scaled <- t(t(raw) * factors)
  quality <- copy(samples)
  quality[, ':='(sample_total = as.numeric(total), multiplier = factors,
                 n_observed = colSums(is.finite(raw)), n_na = colSums(is.na(raw)))]
  put(quality, "samples.tsv")
  put(rows, "protein_identity.tsv")
  put(cbind(rows[, .(source_row, accession)], as.data.table(raw)), "pg_values.tsv")
  put(cbind(rows[, .(source_row, accession)], as.data.table(scaled)), "scaled_values.tsv")
  list(rows = rows, raw = log2(raw), scaled = log2(scaled), factors = factors)
}
