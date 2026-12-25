# 只验收绘图层。以下均为人为构造的坐标、检验字段和前缘标记，不是实测结果或统计模型复算。
# 调用者加载 data.table、figures.R，在本项目 03_outputs 下指定新目录。
test_figures <- function(dest) {
  root <- normalizePath("03_outputs", winslash = "/", mustWork = TRUE)
  if (!dir.exists(dest)) {
    ancestor <- dest
    while (!dir.exists(ancestor) && dirname(ancestor) != ancestor) ancestor <- dirname(ancestor)
    ancestor <- normalizePath(ancestor, winslash = "/", mustWork = TRUE)
    stopifnot(startsWith(paste0(ancestor, "/"), paste0(root, "/")),
              !any(strsplit(chartr("\\", "/", dest), "/", fixed = TRUE)[[1]] == ".."),
              dir.create(dest, recursive = TRUE))
  }
  dest <- normalizePath(dest, winslash = "/", mustWork = TRUE)
  stopifnot(startsWith(paste0(dest, "/"), paste0(root, "/")))
  cfg <- list(fold = 1.5, fdr = 0.05)
  d <- data.table(accession = c("HIGH", "LOW", "OTHER", "GRAY", "NEUTRAL"),
                  gene = c("A", "B", "C", "D", "E"),
                  effect = c(12, -8, 1.5, 0.2, 0), zero_p = c(1e-30, 1e-20, .0002, 1e-90, 1),
                  threshold_p = c(.0001, .001, .01, .8, 1))
  d[, ':='(ratio = 2^effect, low = 2^(effect - .25), high = 2^(effect + .25),
           threshold_bh = p.adjust(threshold_p, "BH"), zero_bh = p.adjust(zero_p, "BH"))]
  d[, primary := threshold_bh < cfg$fdr]
  h <- d[primary == TRUE]
  h[, ':='(strict = c(TRUE, TRUE, FALSE), direction = c("higher", "lower", "higher"),
           either_leading = c(FALSE, TRUE, FALSE))]
  w <- data.table(pathway = "SYNTH_REVERSE", pos = 1:5, gene = c("D", "A", "C", "E", "B"),
                  t = c(100, 3, 1, 0, -12), score = c(-.5, -5/16, -.25, -.75, 0),
                  member = c(FALSE, TRUE, TRUE, FALSE, TRUE), peak = 1:5 == 4)
  w[, leading := member & pos > 4]
  f <- data.table(pathway = "SYNTH_REVERSE", NES = -1.2, bh = .65, status = "tested")
  issue <- data.table(pathway = c("ABSENT", "TOO_SMALL", "UNKNOWN"), NES = NA_real_, bh = NA_real_,
                      status = c("not_in_catalog", "outside_size", "not_estimable"))
  # 逐张取回已写出的图。检查圆元素与检验表的对应关系，同时核对 SVG 上可读的标注。
  checks <- list()
  example <- function(id, source, hits, walk, focus) {
    out <- file.path(dest, id)
    stopifnot(!file.exists(out), dir.create(out))
    rf_table(out, "synthetic_tested.tsv", source)
    rf_table(out, "synthetic_hits.tsv", hits)
    rf_table(out, "synthetic_walk.tsv", walk)
    rf_table(out, "synthetic_focus.tsv", focus)
    counts <- render_figures(source, hits, walk, focus, cfg, out, "Synthetic plotting fixture only")
    paths <- list.files(out, "^Figure1.*[.]svg$", full.names = TRUE)
    stopifnot(length(paths) >= 3L, all(file.size(paths) > 500),
              all(file.size(sub("[.]svg$", ".png", paths)) > 500),
              all(file.size(sub("[.]svg$", ".pdf", paths)) > 500))
    va <- rf_circles(file.path(out, "Figure1A.svg"))
    vc <- rbindlist(lapply(grep("Figure1C_", paths, value = TRUE), rf_circles))
    ia <- match(va$accession, source$accession)
    ic <- match(vc$accession, hits$accession)
    stopifnot(nrow(va) == nrow(source), !anyDuplicated(va$accession), !anyNA(ia),
              all((va$fill != "#808080") == source$primary[ia]),
              all((va$fill == "#B54420") == (source$primary & source$effect > 0)[ia]),
              all((va$fill == "#12689A") == (source$primary & source$effect < 0)[ia]),
              nrow(vc) == nrow(hits), !anyDuplicated(vc$accession), !anyNA(ic),
              all((vc$fill == vc$stroke) == hits$strict[ic]),
              all((vc$fill == "#FFFFFF") == !hits$strict[ic]),
              all((vc$stroke == "#12689A") == (hits$effect < 0)[ic]))
    checks[[id]] <<- data.table(case = id, svg_pages = length(paths), A = nrow(va),
                                A_gray = sum(va$fill == "#808080"), C = nrow(vc),
                                C_higher = counts$higher[2], C_lower = counts$lower[2],
                                C_solid = sum(vc$fill == vc$stroke), C_open = sum(vc$fill == "#FFFFFF"),
                                id_match = all(counts$ids_equal))
    list(a = va, c = vc, b = fread(file.path(out, "panel_b.tsv")),
         v = fread(file.path(out, "volcano.tsv")), path = out)
  }
  mixed <- example("mixed", d, h, w, f)
  stopifnot(mixed$c[accession == "LOW", fill] == "#12689A",
            mixed$c[accession == "HIGH", fill] == "#B54420",
            mixed$c[accession == "OTHER", fill] == "#FFFFFF",
            mixed$b$peak_rank == which.min(w$score), mixed$b$peak_score == -.75,
            mixed$b$NES < 0, mixed$b$bh > cfg$fdr,
            mixed$v[accession == "GRAY", y_new] == 90,
            mixed$v[accession == "GRAY", threshold_bh] > cfg$fdr,
            mixed$a[accession == "GRAY", fill] == "#808080",
            mixed$a[which.min(cy), accession] == "GRAY",
            all(abs(mixed$v$y_new + log10(mixed$v$zero_p)) < 1e-10))
  bp <- readLines(file.path(mixed$path, "Figure1B_01.svg"), encoding = "UTF-8")
  stopifnot(any(grepl("NES = -1.200", bp, fixed = TRUE)),
            any(grepl("at or above 0.05", bp, fixed = TRUE)),
            any(grepl("rank 4", bp, fixed = TRUE)))
  missing <- example("unavailable", d, h[0], w[0], issue)
  stopifnot(identical(missing$b$status, issue$status))
  empty <- example("empty", d, h[0], w[0], f[0])
  stopifnot(empty$b$status == "no_focus_requested")
  off <- copy(d)
  off[, ':='(threshold_p = 1, threshold_bh = 1, primary = FALSE)]
  nohit <- example("no_primary", off, h[0], w, f)
  stopifnot(nrow(nohit$c) == 0, all(nohit$a$fill == "#808080"))
  lower <- copy(w)
  lower[, ':='(member = pos == 5, score = c(-.25, -.5, -.75, -1, 0))]
  one <- example("lower_only", d, h[direction == "lower"], lower, f)
  stopifnot(nrow(one$c) == 1L, one$c$stroke == "#12689A")
  # 故意超过单页容量，且让多个蛋白组完全重合。所有登录号仍须保留在图中。
  many <- h[rep(1L, 33)]
  many[, ':='(accession = paste0("L", seq_len(.N)), gene = paste0("G", seq_len(.N)))]
  many[1, accession := "P&Q;EXTRA"]
  many[, strict := seq_len(.N) %% 2 == 1L]
  many[, either_leading := TRUE]
  set <- data.table(pathway = "SYNTH_POSITIVE", NES = 2.1, bh = .01, status = "tested")
  ranks <- data.table(pathway = set$pathway, pos = 1:34, gene = c(many$gene, "E"),
                      t = c(rep(3, 33), 0), score = c((1:33) / 33, 0),
                      member = 1:34 <= 33, peak = 1:34 == 33)
  ranks[, leading := member]
  panel <- rbind(many[, names(d), with = FALSE], d[gene == "E"])
  pages <- example("higher_only_pages", panel, many, ranks, set)
  stopifnot(nrow(pages$c) == 33L, file.exists(file.path(pages$path, "Figure1C_02.svg")))
  # 刻意重复主键，确认流程在绘图前报错。
  bad <- tryCatch({
    render_figures(rbind(d, d[1]), h, w, f, cfg, dest, "Duplicate accession")
    FALSE
  }, error = function(e) grepl("anyDuplicated", conditionMessage(e), fixed = TRUE))
  stopifnot(bad)
  checks <- rbindlist(checks)
  rf_table(dest, "figure_tests.tsv", checks)
  message("PASS | SVG readback, identifiers, directions, solid/open marks, high grey point, negative peak, unavailable sets, pagination, duplicate rejection")
  invisible(checks)
}
