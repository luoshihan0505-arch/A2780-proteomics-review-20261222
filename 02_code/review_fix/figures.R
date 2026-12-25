# 图 1。沿用 paper_screen_20261222_fig1A/figures.R 的底图、配色和分层含义。
# 由主流程传入同一次拟合的表和配置。绘图不再筛人、不重新校正、不读取历史常量。
# 所有导出为新目录内的原子写入。A 和 C 在保存后回读 SVG，逐个核对点和登录号。
rf_put <- function(dest, name, writer) {
  target <- file.path(dest, name)
  tmp <- tempfile(pattern = "partial_", tmpdir = dest)
  if (file.exists(target)) stop("Refusing to overwrite ", target)
  writer(tmp)
  if (!isTRUE(file.size(tmp) > 0) || !file.rename(tmp, target)) stop("Cannot export ", target)
  invisible(target)
}
rf_table <- function(dest, name, x) {
  rf_put(dest, name, function(f) fwrite(x, f, sep = "\t", na = "NA"))
}

# 用 svglite 的实际 circle 元素保存 accession。对 XML 属性做转义，支持组合登录号。
rf_escape <- function(x, decode = FALSE) {
  src <- c("&", "'", "<", ">", '"')
  dst <- c("&amp;", "&apos;", "&lt;", "&gt;", "&quot;")
  for (i in if (decode) rev(seq_along(src)) else seq_along(src)) {
    x <- if (decode) gsub(dst[i], src[i], x, fixed = TRUE) else gsub(src[i], dst[i], x, fixed = TRUE)
  }
  x
}
rf_circles <- function(file) {
  lines <- grep("^<circle ", readLines(file, encoding = "UTF-8"), value = TRUE)
  attr <- function(s) sub(paste0("^.* ", s, "='([^']*)'.*$"), "\\1", lines)
  colour <- function(s) sub(paste0("^.* ", s, ": ([^;]*);.*$"), "\\1", lines)
  data.table(accession = rf_escape(attr("data-accession"), TRUE),
             cx = as.numeric(attr("cx")), cy = as.numeric(attr("cy")),
             r = as.numeric(attr("r")), stroke = colour("stroke"), fill = colour("fill"))
}

# A 和 C 不用圆点装饰图例，以保证圆点与蛋白组一一对应。保留实际几何、着色与顺序。
rf_device <- function(dest, stem, height, draw, expected = NULL, width = 204) {
  for (ext in c("svg", "pdf", "png")) {
    name <- paste0(stem, ".", ext)
    render <- function(tmp) {
      switch(ext,
        svg = svglite::svglite(tmp, width / 25.4, height / 25.4, pointsize = 10, bg = "white"),
        pdf = grDevices::cairo_pdf(tmp, width / 25.4, height / 25.4, pointsize = 10, bg = "white"),
        png = ragg::agg_png(tmp, width, height, units = "mm", res = 300, pointsize = 10, background = "white"))
      par(family = "Arial", mar = rep(0, 4), xaxs = "i", yaxs = "i", lend = 1)
      tryCatch({
        plot.new()
        plot.window(xlim = c(0, width), ylim = c(height, 0))
        draw()
      }, finally = dev.off())
      if (ext == "svg" && !is.null(expected)) {
        svg <- readLines(tmp, encoding = "UTF-8")
        k <- grep("^<circle ", svg)
        stopifnot(length(k) == nrow(expected))
        if (length(k)) {
          svg[k] <- paste0("<circle data-accession='", rf_escape(expected$accession), "' ", substring(svg[k], 9L))
          writeLines(enc2utf8(svg), tmp, useBytes = TRUE)
        }
      }
    }
    rf_put(dest, name, render)
  }
  if (is.null(expected)) return(invisible(NULL))
  fname <- paste0(stem, ".svg")
  actual <- rf_circles(file.path(dest, fname))
  # 设备以 1/72 英寸输出，两位小数。核查坐标、半径、边界、填色和边线。
  mm <- 72 / 25.4
  stopifnot(nrow(actual) == nrow(expected),
            identical(actual$accession, expected$accession),
            identical(actual$fill, expected$fill), identical(actual$stroke, expected$stroke),
            all(abs(actual$cx - mm * expected$x) <= 0.01),
            all(abs(actual$cy - mm * expected$y) <= 0.01),
            all(actual$r > 0 & actual$cx > actual$r & actual$cy > actual$r &
                actual$cx + actual$r < width * mm & actual$cy + actual$r < height * mm))
  actual[, svg := rep(fname, .N)]
  actual
}

render_figures <- function(d, hits, walk, focus, cfg, dest, subtitle) {
  root <- normalizePath("03_outputs", winslash = "/", mustWork = TRUE)
  dest <- normalizePath(dest, winslash = "/", mustWork = TRUE)
  stopifnot(startsWith(paste0(dest, "/"), paste0(root, "/")),
            length(cfg$fold) == 1, is.finite(cfg$fold), cfg$fold > 1,
            length(cfg$fdr) == 1, is.finite(cfg$fdr), cfg$fdr > 0, cfg$fdr < 1)
  cols <- c("accession", "gene", "effect", "ratio", "low", "high", "zero_p", "zero_bh",
            "threshold_p", "threshold_bh", "primary")
  stopifnot(all(cols %in% names(d)), all(c(cols, "strict", "direction") %in% names(hits)),
            !anyNA(d$accession), all(nzchar(d$accession)), !anyDuplicated(d$accession),
            !anyDuplicated(hits$accession), !anyDuplicated(hits$gene),
            all(is.finite(d$effect)), all(is.finite(d$zero_p) & d$zero_p >= 0 & d$zero_p <= 1),
            all(is.finite(d$threshold_bh) & d$threshold_bh >= 0 & d$threshold_bh <= 1),
            all(d$primary == (d$threshold_bh < cfg$fdr)), all(d$effect[d$primary] != 0),
            !anyNA(hits$strict), all(hits$primary),
            all(hits$direction == ifelse(hits$effect > 0, "higher", "lower")),
            all(hits$low > 0 & hits$low <= hits$ratio & hits$ratio <= hits$high &
                is.finite(hits$high) & abs(log2(hits$ratio) - hits$effect) < 1e-8))
  ix <- match(hits$accession, d$accession)
  stopifnot(!anyNA(ix))
  for (field in cols) {
    if (!identical(hits[[field]], d[[field]][ix])) stop("Inconsistent panel C column: ", field)
  }
  # 用配置生成图上的文字和竖线。灰点的高度与颜色回答两个不同的检验问题。
  fold <- log2(cfg$fold)
  criterion <- sprintf("TREAT   |   %g-fold margin   |   BH-adjusted P < %g across all tested protein groups", cfg$fold, cfg$fdr)
  ink <- "#172E41"
  muted <- "#456072"
  pale <- "#DDE5EA"
  palette <- c(higher = "#B54420", lower = "#12689A", other = "#808080")
  txt <- function(x, y, s, pt = 9, col = ink, align = 0, bold = FALSE, space = Inf, ...) {
    font <- if (bold) 2L else 1L
    size <- min(pt / 10, space / max(c(0.01, strwidth(s, cex = 1, font = font))))
    text(x, y, s, cex = size, col = col, font = font, adj = c(align, 0.5), ...)
  }
  line <- function(x, y, xx, yy, col = pale, lwd = 0.6, lty = 1) {
    segments(x, y, xx, yy, col = col, lwd = lwd, lty = lty)
  }
  heading <- function(letter, title, page = "") {
    txt(5, 6, letter, 14, bold = TRUE)
    txt(13, 6, title, 12, bold = TRUE, space = 154)
    txt(199, 6, page, 8.5, muted, 1)
    txt(5, 13, subtitle, 9, muted, space = 194)
    line(5, 18, 199, 18)
  }
  footer <- function(y, s) {
    line(5, y - 4, 199, y - 4)
    txt(5, y, s, 8.6, muted, space = 194)
  }
  # A | 绘图顺序先灰后彩。全部受检点都有公开的实际绘制序号，包括坐标重合者。
  keep <- intersect(c(cols, "source_row", "group_id"), names(d))
  v <- copy(d[, ..keep])
  v[, colour_group := fifelse(!primary, "other", fifelse(effect > 0, "higher", "lower"))]
  v[, `:=`(within_margin = abs(effect) <= fold, fill = unname(palette[colour_group]),
           y_new = -log10(zero_p), p_underflow = zero_p == 0)]
  # 精度下溢时保留原值 0 和显式标记，只在绘图坐标上另设一档，不改 P 或 BH 判定。
  v[p_underflow == TRUE, y_new := ceiling(max(1, v$y_new[is.finite(v$y_new)])) + 1]
  setorder(v, primary, accession)
  v[, draw_index := seq_len(.N)]
  xt <- pretty(c(-1, 1) * max(fold, abs(v$effect)) * 1.03, n = 8)
  yt <- pretty(c(0, 1.04 * max(1, v$y_new)), n = 5)
  ax <- function(x) 110 + 86 * x / max(xt)
  ay <- function(y) 98 - 57 * y / max(yt)
  v[, `:=`(x_mm = ax(effect), y_mm = ay(y_new))]
  poly_a <- function() {
    heading("A", sprintf("Abundance shifts across %s tested protein groups", format(nrow(v), big.mark = ",")))
    txt(5, 23, paste("Color by", criterion), 9, space = 194)
    txt(5, 30, sprintf("%d lower", sum(v$colour_group == "lower")), 10, palette["lower"], bold = TRUE)
    txt(102, 30, sprintf("%d outside the primary list", sum(!v$primary)), 9.5, palette["other"], .5, TRUE)
    txt(199, 30, sprintf("%d higher", sum(v$colour_group == "higher")), 10, palette["higher"], 1, TRUE)
    for (j in yt) {
      line(24, ay(j), 196, ay(j))
      txt(22, ay(j), j, 8.8, muted, 1)
    }
    line(24, 40, 24, 100, muted)
    line(24, 100, 196, 100, muted)
    for (j in xt) {
      line(ax(j), 100, ax(j), 101.4, muted)
      txt(ax(j), 104, j, 8.8, muted, .5)
    }
    txt(6, 70, "-log10(raw P) for the zero-effect test", 9.5, align = .5, srt = 90, space = 65)
    txt(110, 110, "log2 fold change (resistant / sensitive)", 9.5, align = .5)
    line(ax(c(-fold, fold)), 40, ax(c(-fold, fold)), 99, "#8294A0", .8, 2)
    if (nrow(v)) {
      points(v$x_mm, v$y_mm, pch = 16, cex = if (nrow(v) < 200) .92 else .43,
             col = paste0(v$fill, ifelse(v$primary, "C0", "94")))
    } else txt(110, 70, "No protein groups tested", 10, align = .5)
    if (any(v$p_underflow)) {
      txt(5, 115, sprintf("%d numerical P = 0 values drawn at y = %g.", sum(v$p_underflow), max(v$y_new)), 8, muted)
    }
    footer(122, "Height uses raw moderated t-test P against zero. Dashed lines mark the fold margin. Only color encodes selection.")
  }
  av <- rf_device(dest, "Figure1A", 127, poly_a, v[, .(accession, x = x_mm, y = y_mm, fill, stroke = rep("none", .N))])
  stopifnot(setequal(av$accession, d$accession))
  rf_table(dest, "volcano.tsv", v)

  # B | 按专题分页。峰位和前缘取自同一次排序的 walk，保留反向和未显著曲线。
  f <- if (nrow(focus)) copy(focus) else data.table(
    pathway = NA_character_, NES = NA_real_, bh = NA_real_, status = "no_focus_requested")
  stopifnot(!anyDuplicated(f$pathway))
  if (nrow(walk)) stopifnot(all(walk$pathway %in% f$pathway), !anyDuplicated(walk, by = c("pathway", "pos")))
  f[, `:=`(page = seq_len(.N), n_ranked = 0L, n_members = 0L, n_leading = 0L,
           peak_rank = NA_integer_, peak_score = NA_real_, svg = sprintf("Figure1B_%02d.svg", seq_len(.N)))]
  for (i in seq_len(nrow(f))) {
    a <- if (nrow(walk)) walk[pathway == f$pathway[i]][order(pos)] else walk
    if (nrow(a)) {
      stopifnot(!anyNA(a$peak), sum(a$peak) == 1L, all(is.finite(a$score)), !anyNA(a$member),
                !anyNA(a$leading), all(!a$leading | a$member), !anyDuplicated(a$gene),
                all(a$pos == seq_len(nrow(a))))
      f[i, `:=`(n_ranked = nrow(a), n_members = sum(a$member), n_leading = sum(a$leading),
              peak_rank = as.integer(a$pos[a$peak]), peak_score = a$score[a$peak])]
    } else if (isTRUE(f$status[i] == "tested")) stop("Missing walk for tested set: ", f$pathway[i])
    poly_b <- function() {
      heading("B", "Gene set enrichment across the full ranking", sprintf("%d / %d", i, nrow(f)))
      txt(5, 24, if (is.na(f$pathway[i])) "No focus requested" else f$pathway[i], 10, bold = TRUE, space = 194)
      state <- switch(as.character(f$status[i]),
        no_focus_requested = "No optional gene sets were requested.",
        not_in_catalog = "This set was absent from the supplied catalogue.",
        outside_size = "The overlap with ranked genes fell outside the eligible size range.",
        not_estimable = "An enrichment estimate was unavailable for this set.",
        tested = "Tested", as.character(f$status[i]))
      if (!nrow(a)) {
        txt(5, 41, state, 10, muted, space = 194)
        footer(59, "No running score is shown. Consult the full enrichment table for the complete testing family.")
        return(invisible(NULL))
      }
      p <- f$bh[i]
      fdr_text <- if (!is.finite(p)) "BH unavailable" else
        sprintf("BH P = %.4g   |   %s %g", p, if (p < cfg$fdr) "below" else "at or above", cfg$fdr)
      txt(5, 31, sprintf("%s   |   NES = %.3f   |   %s   |   %d genes ranked", state, f$NES[i], fdr_text, nrow(a)), 9, muted, space = 194)
      n <- nrow(a)
      xr <- unique(c(1, pretty(c(1, n), n = 5), n))
      xr <- sort(xr[xr >= 1 & xr <= n & xr == floor(xr) &
                      (xr == 1 | xr == n | (xr > .08 * n & xr < .92 * n))])
      yr <- range(0, a$score)
      if (diff(yr) == 0) yr <- c(-.1, .1)
      ys <- pretty(yr, 5)
      xx <- function(x) 25 + 169 * (x - 1) / max(n - 1, 1)
      yy <- function(y) 83 - 43 * (y - min(ys)) / diff(range(ys))
      for (j in ys) {
        line(25, yy(j), 194, yy(j), if (j == 0) muted else pale)
        txt(22.5, yy(j), format(signif(j, 4)), 8.5, muted, 1, space = 11)
      }
      txt(6, 61, "Running enrichment score", 9, align = .5, srt = 90)
      line(25, 40, 25, 83, muted)
      lines(xx(a$pos), yy(a$score), col = "#007B72", lwd = 1.2)
      points(xx(a$pos[a$peak]), yy(a$score[a$peak]), pch = 21, bg = "#734B97", col = "white", cex = 1.15)
      txt(22.5, 89, "Members", 8, muted, 1)
      txt(22.5, 94, "Leading", 8, muted, 1)
      for (j in 1:2) {
        sel <- if (j == 1) a$member else a$leading
        if (any(sel)) line(xx(a$pos[sel]), 82 + 5 * j, xx(a$pos[sel]), 86 + 5 * j, c("#007B72", "#734B97")[j], .55)
      }
      line(25, 98, 194, 98, muted)
      for (j in xr) txt(xx(j), 102, format(j, big.mark = ","), 8.5, muted, .5)
      txt(25, 109, "Higher in resistant", 9, palette["higher"])
      txt(109, 109, "Rank by signed moderated t", 9, align = .5)
      txt(194, 109, "Lower in resistant", 9, palette["lower"], 1)
      footer(119, sprintf("Purple point at rank %d   |   Members = %d   |   Leading edge = %d   |   BH across all tested sets",
                          f$peak_rank[i], f$n_members[i], f$n_leading[i]))
    }
    rf_device(dest, sprintf("Figure1B_%02d", i), if (nrow(a)) 124 else 65, poly_b)
  }
  rf_table(dest, "panel_b.tsv", f)

  # C | 直接使用完整双向专题主命中表。附加检查只决定填色，方向和前缘单列。
  b <- copy(hits)
  setorder(b, -effect, gene, accession)
  if (!"either_leading" %in% names(b)) b[, either_leading := rep(NA, .N)]
  per_page <- 28L
  np <- max(1L, ceiling(nrow(b) / per_page))
  ct <- pretty(c(-1, 1) * max(fold, abs(log2(b$low)), abs(log2(b$high))) * 1.02, n = 6)
  cx <- function(x) 111 + 38 * x / max(ct)
  b[, `:=`(page = (seq_len(.N) - 1L) %/% per_page + 1L, draw_index = seq_len(.N),
           x_mm = cx(effect), y_mm = 48 + ((seq_len(.N) - 1L) %% per_page) * 6,
           stroke = unname(palette[direction]))]
  b[, fill := fifelse(strict, stroke, "#FFFFFF")]
  proofs <- vector("list", np)
  for (i in seq_len(np)) {
    m <- b[page == i]
    height <- 68 + 6 * max(1, nrow(m))
    poly_c <- function() {
      heading("C", sprintf("Primary hits in the selected gene sets (n = %d)", nrow(b)), sprintf("%d / %d", i, np))
      txt(5, 23, sprintf("%d higher", sum(b$direction == "higher")), 9.5, palette["higher"], bold = TRUE)
      txt(33, 23, sprintf("%d lower", sum(b$direction == "lower")), 9.5, palette["lower"], bold = TRUE)
      txt(199, 23, sprintf("Solid = all additional checks (%d)     Open = other primary hits (%d)", sum(b$strict), sum(!b$strict)),
          9, muted, 1, space = 131)
      if (nrow(m)) {
        txt(5, 32, "Gene", 8.5, bold = TRUE)
        txt(34, 32, "Accession", 8.5, bold = TRUE)
        txt(111, 32, "log2 fold change and pointwise 95% interval", 8.5, align = .5, bold = TRUE)
        txt(166, 32, "Ratio", 8.5, align = 1, bold = TRUE)
        txt(175, 32, "Edge", 8.5, align = .5, bold = TRUE)
        txt(199, 32, "Direction", 8.5, align = 1, bold = TRUE)
        shade <- m$y_mm[seq(1, nrow(m), 2)]
        rect(4, shade - 3, 200, shade + 3, border = NA, col = "#F1F6F8")
        for (j in ct) {
          line(cx(j), 44, cx(j), max(m$y_mm) + 3, if (j == 0) muted else pale)
          txt(cx(j), 40, j, 8.2, muted, .5)
        }
        for (k in seq_len(nrow(m))) {
          y <- m$y_mm[k]
          txt(5, y, m$gene[k], 8.8, space = 27)
          id <- m$accession[k]
          if (strwidth(id, cex = .62) > 36) id <- paste("Table row", m$draw_index[k])
          txt(34, y, id, 8.2, muted, space = 36)
          txt(166, y, sprintf("%.3g", m$ratio[k]), 8.5, m$stroke[k], 1, space = 14)
          txt(175, y, if (is.na(m$either_leading[k])) "n/a" else if (m$either_leading[k]) "yes" else "no", 8.5, muted, .5)
          txt(199, y, m$direction[k], 8.5, m$stroke[k], 1)
        }
        line(cx(log2(m$low)), m$y_mm, cx(log2(m$high)), m$y_mm, m$stroke, 1.25)
        points(m$x_mm, m$y_mm, pch = 21, col = m$stroke, bg = m$fill, cex = .96, lwd = 1.1)
      } else {
        msg <- if (!nrow(focus)) "No gene sets requested." else if (any(f$status == "tested"))
          "No representatives met the primary rule in the selected sets." else "No testable focus available."
        txt(5, 39, msg, 10, muted)
      }
      txt(5, height - 14, "Ratio = resistant / sensitive. Edge = leading edge of any displayed set. Additional checks use the same samples.",
          8.5, muted, space = 194)
      footer(height - 5, criterion)
    }
    proofs[[i]] <- rf_device(dest, sprintf("Figure1C_%02d", i), height, poly_c,
                             m[, .(accession, x = x_mm, y = y_mm, fill, stroke)])
  }
  cv <- rbindlist(proofs)
  stopifnot(setequal(cv$accession, hits$accession), nrow(cv) == nrow(hits),
            all((cv$fill != "#FFFFFF") == hits$strict[match(cv$accession, hits$accession)]))
  rf_table(dest, "panel_c.tsv", b)
  rf_table(dest, "svg_points.tsv", rbind(av, cv))
  tally <- function(panel, source, svg, colours) {
    data.table(panel = panel, source_n = nrow(source), circles = nrow(svg),
               higher = sum(colours == palette["higher"]), lower = sum(colours == palette["lower"]),
               other = sum(colours == palette["other"]), ids_equal = setequal(source$accession, svg$accession))
  }
  counts <- rbind(tally("A", d, av, av$fill), tally("C", hits, cv, cv$stroke))
  counts[, `:=`(strict = c(NA_integer_, sum(cv$fill != "#FFFFFF")), open = c(NA_integer_, sum(cv$fill == "#FFFFFF")))]
  stopifnot(counts$higher[1] == sum(d$primary & d$effect > 0), counts$lower[1] == sum(d$primary & d$effect < 0),
            counts$other[1] == sum(!d$primary), counts$higher[2] == sum(hits$direction == "higher"),
            counts$lower[2] == sum(hits$direction == "lower"))
  rf_table(dest, "figure_counts.tsv", counts)
  captions <- c(subtitle,
    sprintf("A　火山图含全部 %d 个受检蛋白组。横轴为耐药组相对敏感组的 log2 倍数变化，纵轴为零效应检验的 −log10(原始 P)。", nrow(d)),
    sprintf("颜色由 %g 倍 TREAT 检验的全表 BH 校正值决定。小于 %g 时按方向着色，其余为灰色。竖线表示倍数界限。逐点对照见 volcano.tsv。", cfg$fold, cfg$fdr),
    if (any(v$p_underflow)) sprintf("原始 P 出现数值零的 %d 个点以 y = %g 展示，见 p_underflow 标记。", sum(v$p_underflow), max(v$y_new)),
    "B　按零效应检验带符号的 moderated t 从高到低排序。紫点为有方向的富集峰，短线分别标记成员和前缘。BH 覆盖全库合格集合，专题状态见 panel_b.tsv。",
    sprintf("C　专题成员并集内通过全表主判定的基因代表共 %d 个。左右位置及线段表示 log2 倍数变化与逐项 95%% 区间，Ratio 为原始倍数。", nrow(b)),
    sprintf("实心表示通过全部附加检查的 %d 个代表，空心为其余 %d 个。Direction 表示方向，Edge 标明是否进入任一专题前缘。两者均不决定实空心。", sum(b$strict), sum(!b$strict)),
    "专题子集沿用全部受检蛋白组的 BH 校正值，子集本身的错误发现率未知。附加检查与富集使用同批样本。组合登录号过长时按 panel_c.tsv 数据行号查阅。")
  rf_put(dest, "figure_captions.txt", function(path) writeLines(enc2utf8(captions), path, useBytes = TRUE))
  message(sprintf("Figure SVG check passed | A %d/%d | C %d/%d | C solid %d", nrow(av), nrow(d), nrow(cv), nrow(hits), sum(b$strict)))
  invisible(counts)
}
