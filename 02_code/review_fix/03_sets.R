# 依次读取每个文件的全部集合，按实际分析背景取交集，然后按大小过滤。
read_sets <- function(files) {
  parts <- lapply(files, function(file) {
    lines <- readLines(file, warn = FALSE, encoding = "UTF-8")
    rows <- strsplit(lines[nzchar(lines)], "\t", fixed = TRUE)
    if (!length(rows) || any(lengths(rows) < 3L)) stop("Malformed GMT: ", basename(file))
    names(rows) <- vapply(rows, "[", character(1), 1L)
    lapply(rows, function(row) unique(row[-c(1L, 2L)]))
  })
  sets <- do.call(c, unname(parts))
  if (anyDuplicated(names(sets)) || any(!nzchar(names(sets)))) {
    stop("GMT set identifiers must be non-empty and unique across files")
  }
  list(sets = sets, source = rep(basename(files), lengths(parts)))
}

restrict_sets <- function(sets, genes, cfg) {
  measured <- lapply(sets, intersect, y = genes)
  measured[lengths(measured) >= cfg$min_size & lengths(measured) <= cfg$max_size]
}

rank_enrichment <- function(ranked, sets, cfg) {
  scores <- setNames(ranked$signed_t, ranked$gene)
  ans <- data.table(pathway = character(), pval = numeric(), log2err = numeric(),
                    ES = numeric(), NES = numeric(), size = integer(),
                    bh = numeric(), domain = character(), lead_n = integer(), lead = character())
  if (!length(sets)) return(ans)
  # 覆盖全背景的集合没有集合外对照。保留相关行和检验家族大小，统计量记缺失。
  eligible <- lengths(sets) < length(scores) & any(scores != 0)
  if (any(eligible)) {
    set.seed(cfg$seeds)
    ans <- fgsea::fgseaMultilevel(
      pathways = sets[eligible], stats = scores, minSize = cfg$min_size, maxSize = cfg$max_size,
      sampleSize = 101L, nPermSimple = 10000L, scoreType = "std", gseaParam = 1, eps = 1e-20,
      BPPARAM = BiocParallel::SerialParam(progressbar = FALSE, RNGseed = cfg$seeds)
    )
    ans[, ':='(lead_n = lengths(leadingEdge),
               lead = vapply(leadingEdge, paste, character(1), collapse = ";"))]
    ans[, c("leadingEdge", "padj") := NULL]
  }
  if (any(!eligible)) {
    excluded <- data.table(pathway = names(sets)[!eligible], size = lengths(sets)[!eligible],
                           lead_n = 0L, lead = "")
    ans <- rbindlist(list(ans, excluded), fill = TRUE)
  }
  stopifnot(nrow(ans) == length(sets), setequal(ans$pathway, names(sets)))
  ans[, bh := p.adjust(pval, "BH", n = length(sets))]
  ans[, domain := sub("_.*", "", pathway)]
  setcolorder(ans, c("pathway", "pval", "log2err", "ES", "NES", "size",
                     "bh", "domain", "lead_n", "lead"))
  setorder(ans, bh, pval, pathway, na.last = TRUE)
  ans
}

# 有任一原始集合注释的受检代表基因构成联合背景。两个方向和所有集合一起校正。
directional_ora <- function(ranked, sets, background) {
  if (!length(sets)) {
    return(data.table(pathway = character(), side = character(), background = integer(),
                      selected = integer(), members = integer(), success = integer(),
                      p = numeric(), bh = numeric()))
  }
  result <- rbindlist(lapply(c(1, -1), function(direction) {
    selected <- ranked[primary & sign(effect) == direction & gene %chin% background, gene]
    n <- lengths(sets)
    k <- vapply(sets, function(x) sum(x %chin% selected), integer(1))
    data.table(pathway = names(sets), side = if (direction == 1) "higher" else "lower",
               background = length(background), selected = length(selected), members = n, success = k,
               p = phyper(k-1, n, length(background)-n, length(selected), lower.tail = FALSE))
  }))
  result[, bh := p.adjust(p, "BH", n=.N)]
  setorder(result, bh, p, pathway)
  result
}

# CAMERA 使用完整代表基因，单独计算大小和校正范围。
complete_camera <- function(y, design, sets) {
  ans <- data.table(pathway = names(sets), NGenes = lengths(sets),
                    Direction = rep(NA_character_, length(sets)), PValue = rep(NA_real_, length(sets)))
  eligible <- which(lengths(sets) < nrow(y))
  if (length(eligible)) {
    idx <- lapply(sets[eligible], match, table = rownames(y))
    fit <- limma::camera(y, index = idx, design = design, contrast = 2L,
                         inter.gene.cor = 0.01, trend.var = TRUE, sort = FALSE)
    stopifnot(identical(rownames(fit), names(idx)))
    ans[eligible, ':='(Direction = as.character(fit$Direction), PValue = fit$PValue)]
  }
  ans[, bh := p.adjust(PValue, "BH", n = length(sets))]
  ans[, FDR := bh]
  setcolorder(ans, c("pathway", "NGenes", "Direction", "PValue", "FDR", "bh"))
  ans
}

analyse_sets <- function(files, fit, cfg, put) {
  catalog <- read_sets(files)
  ranked <- fit$ranked
  sets <- restrict_sets(catalog$sets, ranked$gene, cfg)
  background <- intersect(unique(unlist(catalog$sets, use.names = FALSE)), ranked$gene)
  complete <- ranked[complete == TRUE]
  y <- fit$y[match(complete$accession, rownames(fit$y)), , drop = FALSE]
  rownames(y) <- complete$gene
  stopifnot(!anyNA(y))
  camera_sets <- restrict_sets(catalog$sets, complete$gene, cfg)
  put(data.table(pathway = names(catalog$sets), file = catalog$source,
                 members = lengths(catalog$sets), ranked_test = names(catalog$sets) %in% names(sets),
                 complete_test = names(catalog$sets) %in% names(camera_sets)), "set_inventory.tsv")
  gsea <- rank_enrichment(ranked, sets, cfg)
  put(gsea, "gsea_all.tsv")
  put(directional_ora(ranked, sets, background), "ora_all.tsv")
  put(complete_camera(y, fit$design, camera_sets), "camera_all.tsv")
  list(gsea=gsea, catalog=catalog$sets,sets=sets,n_background=length(background),n_complete=nrow(complete))
}
