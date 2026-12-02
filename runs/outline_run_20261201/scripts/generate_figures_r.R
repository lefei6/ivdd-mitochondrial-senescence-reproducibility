#!/usr/bin/env Rscript

# Native R rendering for the manuscript figures.
# Only the R base distribution is required.

ROOT <- Sys.getenv("PAPER_R_ROOT", unset = getwd())
RESULTS <- file.path(ROOT, "results")
FIG_PNG <- file.path(ROOT, "figures", "png")
FIG_PDF <- file.path(ROOT, "figures", "pdf")
FIG_SVG <- file.path(ROOT, "figures", "svg")
dir.create(FIG_PNG, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_PDF, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_SVG, recursive = TRUE, showWarnings = FALSE)

CB <- list(
  blue = "#0077BB",
  cyan = "#33BBEE",
  teal = "#009988",
  orange = "#EE7733",
  red = "#CC3311",
  magenta = "#EE3377",
  grey = "#BBBBBB",
  black = "#000000",
  white = "#FFFFFF"
)

read_matrix <- function(file) {
  read_csv_utf8(gzfile(file), row.names = 1, check.names = FALSE)
}

read_csv_utf8 <- function(file, ...) {
  args <- list(...)
  if (is.null(args$check.names)) args$check.names <- FALSE
  if (!inherits(file, "connection") && is.null(args$fileEncoding)) {
    args$fileEncoding <- "UTF-8-BOM"
  }
  frame <- do.call(utils::read.csv, c(list(file = file), args))
  frame
}

as_flag <- function(x) {
  tolower(as.character(x)) %in% c("true", "1", "yes")
}

shorten <- function(x, n = 38) {
  ifelse(nchar(x) > n, paste0(substr(x, 1, n - 1), "\u2026"), x)
}

panel_tag <- function(tag) {
  mtext(tag, side = 3, adj = -0.12, line = 0.7, font = 2, cex = 0.95,
        col = CB$black)
}

base_par <- function() {
  par(
    family = "sans",
    bg = CB$white,
    fg = CB$black,
    col.axis = CB$black,
    col.lab = CB$black,
    col.main = CB$black,
    col.sub = CB$black,
    las = 1,
    cex = 0.72,
    lwd = 0.9,
    mgp = c(2.1, 0.55, 0)
  )
}

save_figure <- function(stem, width, height, draw, main) {
  png(
    file.path(FIG_PNG, paste0(stem, ".png")),
    width = width,
    height = height,
    units = "in",
    res = 300,
    bg = CB$white,
    family = "sans"
  )
  base_par()
  par(oma = c(0, 0, 2.2, 0))
  draw()
  mtext(main, outer = TRUE, side = 3, line = 0.45, cex = 1.18, font = 2,
        col = CB$black)
  dev.off()

  svglite::svglite(
    file.path(FIG_SVG, paste0(stem, ".svg")),
    width = width,
    height = height,
    bg = CB$white
  )
  base_par()
  par(oma = c(0, 0, 2.2, 0))
  draw()
  mtext(main, outer = TRUE, side = 3, line = 0.45, cex = 1.18, font = 2,
        col = CB$black)
  dev.off()

  pdf(
    file.path(FIG_PDF, paste0(stem, ".pdf")),
    width = width,
    height = height,
    bg = CB$white,
    family = "sans",
    useDingbats = FALSE
  )
  base_par()
  par(oma = c(0, 0, 2.2, 0))
  draw()
  mtext(main, outer = TRUE, side = 3, line = 0.45, cex = 1.18, font = 2,
        col = CB$black)
  dev.off()
}

roc_points <- function(truth, score) {
  truth <- as.numeric(truth)
  thresholds <- c(Inf, sort(unique(score), decreasing = TRUE), -Inf)
  fpr <- tpr <- numeric(length(thresholds))
  for (i in seq_along(thresholds)) {
    predicted <- score >= thresholds[i]
    fpr[i] <- mean(predicted[truth == 0])
    tpr[i] <- mean(predicted[truth == 1])
  }
  data.frame(fpr = fpr, tpr = tpr)
}

draw_roc <- function(truth, score, color) {
  roc <- roc_points(truth, score)
  lines(roc$fpr, roc$tpr, col = color, lwd = 2.3)
}

stacked_profile <- function(values, bins = 24) {
  if (length(values) > bins) {
    return(quantile(values, probs = seq(0, 1, length.out = bins), na.rm = TRUE))
  }
  sort(values)
}

figure_1 <- function() {
  function() {
    par(mar = c(0.5, 0.5, 0.5, 0.5))
    plot.new()
    plot.window(xlim = c(0, 100), ylim = c(0, 100))

    draw_box <- function(x, y, w, h, title, detail, color) {
      rect(x, y, x + w, y + h, border = color, lwd = 2.2)
      segments(x, y, x, y + h, col = color, lwd = 6)
      text(x + 2.2, y + h - 3.2, title, adj = c(0, 1), font = 2,
           cex = 0.78, col = CB$black)
      text(x + 2.2, y + h - 8.0, detail, adj = c(0, 1), cex = 0.62,
           col = CB$black)
    }

    draw_box(3, 72, 20, 15, "Public data audit",
             "GEO tissue, donors,\nplatform and matrix checks", CB$blue)
    draw_box(28, 72, 20, 15, "Bulk NP discovery",
             "GSE70362: 24 NP\nlow 8 / high 16", CB$teal)
    draw_box(53, 72, 20, 15, "External validation",
             "GSE186542: 6 NP\nearly 3 / advanced 3", CB$orange)
    draw_box(78, 72, 19, 15, "Excluded from NP",
             "GSE124272 / GSE150408\nblood", CB$grey)

    draw_box(13, 48, 24, 15, "Gene set",
             "MitoCarta \u2229 CellAge = 48\nExpanded HAGR = 68", CB$cyan)
    draw_box(40, 48, 20, 15, "Differential analysis",
             "443 DEGs\n1 MSR-DEG: SOD2", CB$red)
    draw_box(64, 48, 23, 15, "Enrichment",
             "GO / KEGG / Reactome\nweak and direction-mixed", CB$magenta)

    draw_box(4, 23, 21, 16, "Machine learning",
             "LASSO + RF + SVM-RFE\nDonor-grouped nested CV", CB$blue)
    draw_box(28, 23, 21, 16, "Reproducibility tests",
             "62 common genes\n51.6% direction agreement", CB$orange)
    draw_box(52, 23, 21, 16, "Single-cell localization",
             "GSE165722\n16,443 QC-passed cells", CB$teal)
    draw_box(76, 23, 21, 16, "MR feasibility gate",
             "13/14 models present\nformal MR not run", CB$grey)

    arrows(23, 79.5, 28, 79.5, length = 0.07, col = "#555555", lwd = 1.2)
    arrows(48, 79.5, 53, 79.5, length = 0.07, col = "#555555", lwd = 1.2)
    arrows(73, 79.5, 78, 79.5, length = 0.07, col = "#555555", lwd = 1.2)
    arrows(38, 72, 29, 63, length = 0.07, col = "#555555", lwd = 1.2)
    arrows(39, 72, 23, 39, length = 0.07, col = "#555555", lwd = 1.2)
    arrows(50, 63, 50, 39, length = 0.07, col = "#555555", lwd = 1.2)
    arrows(60, 63, 72, 63, length = 0.07, col = "#555555", lwd = 1.2)
    arrows(60, 63, 62, 39, length = 0.07, col = "#555555", lwd = 1.2)
    arrows(25, 31, 28, 31, length = 0.07, col = "#555555", lwd = 1.2)
    arrows(49, 31, 52, 31, length = 0.07, col = "#555555", lwd = 1.2)

    rect(16, 5, 84, 14, border = CB$red, lwd = 2.5)
    text(50, 9.5, "Final inference: no reproducible multigene diagnostic signature",
         cex = 0.92, font = 2, col = CB$black)
  }
}

figure_2 <- function() {
  function() {
    meta <- read_csv_utf8(file.path(RESULTS, "bulk_sample_metadata.csv"),
                     check.names = FALSE)
    meta <- meta[meta$dataset == "GSE70362-NP", ]
    expr <- read_matrix(file.path(RESULTS, "GSE70362_NP_expression_log2.csv.gz"))
    de <- read_csv_utf8(file.path(RESULTS, "GSE70362_NP_all_DEGs.csv"),
                   check.names = FALSE)

    layout(matrix(c(1, 2, 3, 4), nrow = 2, byrow = TRUE))

    par(mar = c(3.6, 4.1, 2.2, 1.0))
    values <- lapply(meta$gsm, function(sample) expr[, sample])
    group_cols <- ifelse(grepl("^High", meta$group), CB$orange, CB$blue)
    boxplot(values, names = rep("", nrow(meta)), outline = FALSE,
            col = group_cols, border = CB$black, lwd = 0.75,
            ylim = c(0, 14), ylab = "Expression (log2)", xlab = "",
            axes = FALSE)
    axis(2, col = CB$black, cex.axis = 0.72)
    axis(1, at = seq(1, nrow(meta), by = 4), labels = seq(1, nrow(meta), by = 4),
         cex.axis = 0.72)
    legend("topright", legend = c("Low grade", "High grade"),
           fill = c(CB$blue, CB$orange), border = NA, bty = "n",
           text.col = CB$black, cex = 0.70)
    mtext("A", side = 3, adj = -0.12, line = 0.5, font = 2, cex = 0.95)
    mtext("Sample expression distributions", side = 3, adj = 0, line = 0.5,
          font = 1, cex = 0.78)

    pca <- prcomp(t(as.matrix(expr[, meta$gsm])), scale. = TRUE)
    variance <- summary(pca)$importance[2, 1:2] * 100
    par(mar = c(3.6, 4.1, 2.2, 1.0))
    plot(pca$x[, 1], pca$x[, 2], type = "n",
         xlab = sprintf("PC1 (%.1f%%)", variance[1]),
         ylab = sprintf("PC2 (%.1f%%)", variance[2]),
         col.axis = CB$black, col.lab = CB$black)
    high <- grepl("^High", meta$group)
    points(pca$x[!high, 1], pca$x[!high, 2], pch = 21, cex = 1.15,
           bg = CB$blue, col = CB$black, lwd = 0.7)
    points(pca$x[high, 1], pca$x[high, 2], pch = 21, cex = 1.15,
           bg = CB$orange, col = CB$black, lwd = 0.7)
    legend("topright", legend = c("Low grade", "High grade"),
           pch = 21, pt.bg = c(CB$blue, CB$orange), col = CB$black,
           bty = "n", text.col = CB$black, cex = 0.68)
    mtext("B", side = 3, adj = -0.12, line = 0.5, font = 2, cex = 0.95)
    mtext("PCA of samples", side = 3, adj = 0, line = 0.5, cex = 0.78)

    par(mar = c(3.8, 4.1, 2.2, 1.0))
    de$mlog <- -log10(pmax(de$adj.P, 1e-300))
    significant <- abs(de$log2FC) > 0.5 & de$adj.P < 0.05
    nonsig <- de[!significant, ]
    if (nrow(nonsig) > 2500) {
      set.seed(1)
      nonsig <- nonsig[sample(seq_len(nrow(nonsig)), 2500), ]
    }
    ylim <- c(0, max(quantile(de$mlog, 0.999), 2))
    plot(de$log2FC, pmin(de$mlog, ylim[2]), type = "n",
         xlim = c(-2.2, 2.2), ylim = ylim,
         xlab = "log2 fold change", ylab = "-log10 adjusted P")
    points(nonsig$log2FC, pmin(nonsig$mlog, ylim[2]), pch = 16,
           cex = 0.32, col = adjustcolor(CB$grey, 0.50))
    sig <- de[significant, ]
    points(sig$log2FC, pmin(sig$mlog, ylim[2]), pch = 16, cex = 0.55,
           col = ifelse(sig$log2FC > 0, adjustcolor(CB$red, 0.78),
                        adjustcolor(CB$blue, 0.78)))
    sod <- de[de$gene == "SOD2", ]
    points(sod$log2FC, min(sod$mlog, ylim[2]), pch = 1, cex = 1.8,
           lwd = 2.0, col = CB$magenta)
    text(sod$log2FC + 0.08, min(sod$mlog, ylim[2]) + 0.12, "SOD2",
         adj = 0, font = 2, cex = 0.70, col = CB$black)
    mtext("C", side = 3, adj = -0.12, line = 0.5, font = 2, cex = 0.95)
    mtext("Differential expression", side = 3, adj = 0, line = 0.5, cex = 0.78)

    par(mar = c(3.5, 4.4, 2.2, 1.0))
    top <- head(de[order(de$adj.P), "gene"], 24)
    heat <- as.matrix(expr[top, meta$gsm])
    heat <- t(scale(t(heat)))
    heat[heat > 2.5] <- 2.5
    heat[heat < -2.5] <- -2.5
    palette <- colorRampPalette(c(CB$blue, "#F7F7F7", CB$red))(100)
    image(1:ncol(heat), 1:nrow(heat), t(heat), col = palette, axes = FALSE,
          xlab = "", ylab = "")
    axis(1, at = seq(1, ncol(heat), by = 4),
         labels = seq(1, ncol(heat), by = 4), cex.axis = 0.66)
    axis(2, at = seq(1, nrow(heat), by = 3),
         labels = top[seq(1, nrow(heat), by = 3)], cex.axis = 0.56)
    mtext("Sample", side = 1, line = 2.2, cex = 0.72, col = CB$black)
    mtext("D", side = 3, adj = -0.12, line = 0.5, font = 2, cex = 0.95)
    mtext("Top DEGs across NP samples", side = 3, adj = 0, line = 0.5,
          cex = 0.78)
  }
}

figure_3 <- function() {
  function() {
    de <- read_csv_utf8(file.path(RESULTS, "GSE70362_NP_all_DEGs.csv"),
                   check.names = FALSE)
    deg <- de$gene[abs(de$log2FC) > 0.5 & de$adj.P < 0.05]
    mito <- read_csv_utf8(file.path(ROOT, "data", "genes",
                              "mitocarta3_human_symbols.csv"))$gene
    hagr <- read_csv_utf8(file.path(ROOT, "data", "genes",
                              "hagr_union_human_symbols.csv"))$gene
    go <- read_csv_utf8(file.path(
      RESULTS, "enrichment_up_DEGs_GO_Biological_Process_2025.csv"
    ), check.names = FALSE)
    kegg <- read_csv_utf8(file.path(
      RESULTS, "enrichment_up_DEGs_KEGG_2021_Human.csv"
    ), check.names = FALSE)
    network <- read_csv_utf8(file.path(RESULTS, "network", "string_network.tsv"),
                        sep = "\t", check.names = FALSE)

    layout(matrix(c(1, 2, 3, 4), nrow = 2, byrow = TRUE))

    par(mar = c(0.8, 0.8, 2.8, 0.8))
    plot.new()
    plot.window(xlim = c(0, 10), ylim = c(0, 10))
    circles <- list(c(4.0, 6.1), c(6.0, 6.1), c(5.0, 4.3))
    colors <- c(CB$blue, CB$orange, CB$teal)
    radii <- c(2.55, 2.55, 2.55)
    for (i in 1:3) {
      symbols(circles[[i]][1], circles[[i]][2], circles = radii[i],
              inches = FALSE, add = TRUE,
              bg = adjustcolor(colors[i], 0.12),
              fg = colors[i], lwd = 1.8)
    }
    triple <- length(intersect(intersect(deg, mito), hagr))
    text(5, 5.2, triple, font = 2, cex = 1.3)
    text(3.5, 6.6, length(setdiff(intersect(deg, mito), hagr)), cex = 0.85)
    text(6.5, 6.6, length(setdiff(intersect(mito, hagr), deg)), cex = 0.85)
    text(5.0, 3.4, length(setdiff(intersect(deg, hagr), mito)), cex = 0.85)
    text(2.4, 7.8, "DEGs", font = 2, cex = 0.78)
    text(7.6, 7.8, "MitoCarta", font = 2, cex = 0.78)
    text(5.0, 2.0, "HAGR", font = 2, cex = 0.78)
    mtext("A", side = 3, adj = 0, line = 1.45, font = 2, cex = 0.95)
    mtext("Candidate overlaps", side = 3, adj = 0, line = 0.5, cex = 0.78)

    par(mar = c(3.6, 10.0, 2.2, 1.0))
    go_sig <- go[go$adjusted_p < 0.05, ]
    go_sig <- head(go_sig[order(go_sig$adjusted_p), ], 7)
    score <- -log10(pmax(go_sig$adjusted_p, 1e-12))
    labels <- shorten(sub(" \\(GO:.*$", "", go_sig$term), 42)
    barplot(rev(score), horiz = TRUE, names.arg = rev(labels), las = 1,
            col = CB$teal, border = CB$black, space = 0.28,
            cex.names = 0.57, xlab = "-log10 adjusted P")
    mtext("B", side = 3, adj = -0.10, line = 0.5, font = 2, cex = 0.95)
    mtext("Upregulated GO terms", side = 3, adj = 0, line = 0.5, cex = 0.78)

    par(mar = c(3.6, 10.0, 2.2, 1.0))
    kg <- head(kegg[order(kegg$p_value), ], 7)
    score <- -log10(pmax(kg$p_value, 1e-12))
    labels <- shorten(kg$term, 40)
    barplot(rev(score), horiz = TRUE, names.arg = rev(labels), las = 1,
            col = CB$orange, border = CB$black, space = 0.28,
            cex.names = 0.57, xlab = "-log10 nominal P")
    mtext("C", side = 3, adj = -0.10, line = 0.5, font = 2, cex = 0.95)
    mtext("KEGG terms (nominal)", side = 3, adj = 0, line = 0.5,
          cex = 0.76)

    par(mar = c(0.8, 0.8, 2.8, 0.8))
    genes <- sort(unique(c(network$preferredName_A, network$preferredName_B)))
    angle <- seq(0, 2 * pi, length.out = length(genes) + 1)[-1]
    pos <- cbind(5 + 4.1 * cos(angle), 5 + 3.8 * sin(angle))
    rownames(pos) <- genes
    plot.new()
    plot.window(xlim = c(0, 10), ylim = c(0, 10))
    for (i in seq_len(nrow(network))) {
      a <- pos[network$preferredName_A[i], ]
      b <- pos[network$preferredName_B[i], ]
      lines(c(a[1], b[1]), c(a[2], b[2]),
            col = adjustcolor(CB$grey, 0.70),
            lwd = 0.5 + 2.4 * network$score[i])
    }
    node_col <- ifelse(genes == "SOD2", CB$magenta, CB$blue)
    points(pos[, 1], pos[, 2], pch = 21, cex = 1.6, bg = node_col,
           col = CB$black, lwd = 0.9)
    text(pos[, 1], pos[, 2] + 0.33, genes, cex = 0.55, font = 2,
         col = CB$black)
    text(0.3, 0.2, "Edges: STRING score >=0.40", adj = c(0, 0),
         cex = 0.60, col = CB$black)
    mtext("D", side = 3, adj = 0, line = 1.45, font = 2, cex = 0.95)
    mtext("STRING interaction network", side = 3, adj = 0, line = 0.5,
          cex = 0.78)
  }
}

figure_4 <- function() {
  function() {
    selection <- read_csv_utf8(file.path(RESULTS, "ML_feature_selection.csv"),
                          check.names = FALSE)
    freq <- read_csv_utf8(file.path(RESULTS, "ML_grouped_selection_frequency.csv"),
                     check.names = FALSE)
    performance <- read_csv_utf8(file.path(RESULTS, "ML_model_performance.csv"),
                            check.names = FALSE)
    grouped <- read_csv_utf8(file.path(
      RESULTS, "ML_grouped_nested_performance.csv"
    ), check.names = FALSE)
    scores <- read_csv_utf8(file.path(RESULTS, "ML_sample_scores.csv"),
                       check.names = FALSE)

    flags <- cbind(
      LASSO = as_flag(selection$lasso_top10),
      RF = as_flag(selection$random_forest_top10),
      `SVM-RFE` = as_flag(selection$svm_rfe)
    )
    votes <- rowSums(flags)
    order_idx <- order(-votes, selection$gene)
    top_n <- min(18, nrow(selection))
    idx <- order_idx[seq_len(top_n)]
    mat <- flags[idx, , drop = FALSE]
    genes <- selection$gene[idx]

    layout(matrix(c(1, 1, 2, 3, 4, 5), nrow = 2, byrow = TRUE))

    par(mar = c(3.2, 5.0, 2.2, 1.0))
    image(1:ncol(mat), 1:nrow(mat), t(mat[nrow(mat):1, , drop = FALSE]),
          col = c(CB$white, adjustcolor(CB$blue, 0.88)),
          axes = FALSE, xlab = "", ylab = "")
    axis(1, at = 1:ncol(mat), labels = colnames(mat), cex.axis = 0.66,
         tick = FALSE)
    axis(2, at = seq_len(nrow(mat)), labels = rev(genes), las = 1,
         cex.axis = 0.57, tick = FALSE)
    abline(v = c(1.5, 2.5), col = CB$black, lwd = 0.7)
    mtext("A", side = 3, adj = -0.10, line = 0.5, font = 2, cex = 0.95)
    mtext("Three-algorithm feature-selection votes", side = 3, adj = 0,
          line = 0.5, cex = 0.78)

    par(mar = c(3.8, 7.0, 2.2, 1.0))
    topfreq <- head(freq[order(-freq$selection_count), ], 15)
    barplot(rev(topfreq$selection_count),
            names.arg = rev(topfreq$gene), horiz = TRUE, las = 1,
            col = CB$teal, border = CB$black, xlab = "Outer-fold selections",
            cex.names = 0.58)
    mtext("B", side = 3, adj = -0.10, line = 0.5, font = 2, cex = 0.95)
    mtext("Selection frequency", side = 3, adj = 0, line = 0.5,
          cex = 0.76)

    overlap <- c(
      `All 3` = sum(rowSums(flags) == 3),
      `Exactly 2` = sum(rowSums(flags) == 2),
      `LASSO only` = sum(flags[, 1] & rowSums(flags) == 1),
      `RF only` = sum(flags[, 2] & rowSums(flags) == 1),
      `SVM-RFE only` = sum(flags[, 3] & rowSums(flags) == 1),
      `Not selected` = sum(rowSums(flags) == 0)
    )
    par(mar = c(5.1, 4.2, 2.2, 1.0))
    cols <- c(CB$red, CB$orange, CB$blue, CB$orange, CB$teal, CB$grey)
    barplot(overlap, col = cols, border = CB$black, las = 2,
            cex.names = 0.55, ylab = "Number of genes")
    mtext("C", side = 3, adj = -0.10, line = 0.5, font = 2, cex = 0.95)
    mtext("Algorithm overlap", side = 3, adj = 0, line = 0.5, cex = 0.76)

    par(mar = c(3.8, 4.2, 2.2, 1.0))
    auc_values <- c(
      Apparent = performance$discovery_apparent_AUC[1],
      `Repeated CV` = performance$discovery_repeated_CV_AUC[1],
      `Grouped nested` = grouped$auc_mean[1],
      External = grouped$external_AUC[1]
    )
    plot(seq_along(auc_values), auc_values, type = "n", xlim = c(0.5, 4.5),
         ylim = c(0, 1), xaxt = "n", xlab = "", ylab = "AUC")
    abline(h = 0.5, lty = 3, col = CB$grey)
    segments(seq_along(auc_values), 0, seq_along(auc_values), auc_values,
             col = c(CB$blue, CB$cyan, CB$orange, CB$red), lwd = 2.0)
    points(seq_along(auc_values), auc_values, pch = 21, cex = 1.35,
           bg = c(CB$blue, CB$cyan, CB$orange, CB$red), col = CB$black)
    axis(1, at = seq_along(auc_values), labels = names(auc_values),
         cex.axis = 0.58, las = 2)
    text(seq_along(auc_values), auc_values + 0.055,
         sprintf("%.3f", auc_values), cex = 0.60, col = CB$black)
    mtext("D", side = 3, adj = -0.10, line = 0.5, font = 2, cex = 0.95)
    mtext("AUC by validation design", side = 3, adj = 0, line = 0.5,
          cex = 0.76)

    par(mar = c(3.8, 4.2, 2.2, 1.0))
    discovery <- scores[scores$dataset == "GSE70362-NP", ]
    external <- scores[scores$dataset == "GSE186542", ]
    plot(c(0, 1), c(0, 1), type = "n", xlab = "False-positive rate",
         ylab = "True-positive rate", xlim = c(0, 1), ylim = c(0, 1))
    abline(0, 1, lty = 2, col = CB$grey)
    draw_roc(grepl("^High", discovery$group), discovery$score, CB$blue)
    draw_roc(grepl("^High", external$group), external$score, CB$red)
    legend("bottomright",
           legend = c("Discovery apparent", "External GSE186542"),
           col = c(CB$blue, CB$red), lwd = 2.2, bty = "n",
           text.col = CB$black, cex = 0.65)
    mtext("E", side = 3, adj = -0.10, line = 0.5, font = 2, cex = 0.95)
    mtext("Exploratory model ROC", side = 3, adj = 0, line = 0.5,
          cex = 0.76)
  }
}

figure_5 <- function() {
  function() {
    meta <- read_csv_utf8(file.path(RESULTS, "bulk_sample_metadata.csv"),
                     check.names = FALSE)
    ext_meta <- meta[meta$dataset == "GSE186542", ]
    ext_meta$count_column <- c(
      "NP_control_1_count", "NP_control_2_count", "NP_control_3_count",
      "NP_degenerated_1_count", "NP_degenerated_2_count",
      "NP_degenerated_3_count"
    )
    ext <- read_matrix(file.path(RESULTS,
                                "GSE186542_expression_log2CPM.csv.gz"))
    scores <- read_csv_utf8(file.path(RESULTS, "ML_sample_scores.csv"),
                       check.names = FALSE)
    performance <- read_csv_utf8(file.path(RESULTS, "ML_model_performance.csv"),
                            check.names = FALSE)
    selected <- c("ARG2", "DHRS2", "NBR1", "PYCR1", "SOD2", "UCP3")

    layout(matrix(c(1, 2, 3, 4), nrow = 2, byrow = TRUE))

    par(mar = c(4.4, 6.8, 2.2, 1.0))
    high_samples <- ext_meta$count_column[grepl("^High", ext_meta$group)]
    low_samples <- ext_meta$count_column[grepl("^Low", ext_meta$group)]
    values <- list()
    labels <- character()
    cols <- character()
    for (gene in selected) {
      all_values <- as.numeric(ext[gene, c(high_samples, low_samples)])
      mean_value <- mean(all_values)
      sd_value <- sd(all_values)
      if (!is.finite(sd_value) || sd_value == 0) sd_value <- 1
      values[[length(values) + 1]] <- (as.numeric(ext[gene, high_samples]) -
                                        mean_value) / sd_value
      values[[length(values) + 1]] <- (as.numeric(ext[gene, low_samples]) -
                                        mean_value) / sd_value
      labels <- c(labels, paste0(gene, "\nHigh"), paste0(gene, "\nLow"))
      cols <- c(cols, CB$orange, CB$blue)
    }
    boxplot(values, names = labels, col = cols, border = CB$black,
            outline = FALSE, las = 2, cex.axis = 0.52,
            ylab = "Standardized expression")
    legend("topright", legend = c("High", "Low"),
           fill = c(CB$orange, CB$blue), border = NA, bty = "n",
           text.col = CB$black, cex = 0.65)
    mtext("A", side = 3, adj = -0.10, line = 0.5, font = 2, cex = 0.95)
    mtext("GSE186542 gene-wise standardized expression", side = 3,
          adj = 0, line = 0.5, cex = 0.72)

    par(mar = c(3.8, 4.2, 2.2, 1.0))
    external <- scores[scores$dataset == "GSE186542", ]
    plot(c(0, 1), c(0, 1), type = "n", xlim = c(0, 1), ylim = c(0, 1),
         xlab = "False-positive rate", ylab = "True-positive rate")
    abline(0, 1, lty = 2, col = CB$grey)
    draw_roc(grepl("^High", external$group), external$score, CB$red)
    legend("topleft", legend = "External AUC = 0.111",
           col = CB$red, lwd = 2.3, bty = "n",
           text.col = CB$black, cex = 0.68)
    mtext("B", side = 3, adj = -0.10, line = 0.5, font = 2, cex = 0.95)
    mtext("GSE186542 ROC", side = 3, adj = 0, line = 0.5, cex = 0.78)

    par(mar = c(4.2, 4.2, 2.2, 1.0))
    grouped <- read_csv_utf8(file.path(
      RESULTS, "ML_grouped_nested_performance.csv"
    ), check.names = FALSE)
    auc_values <- c(
      Apparent = performance$discovery_apparent_AUC[1],
      `Repeated CV` = performance$discovery_repeated_CV_AUC[1],
      `Grouped nested` = grouped$auc_mean[1],
      External = grouped$external_AUC[1]
    )
    barplot(auc_values, col = c(CB$blue, CB$cyan, CB$orange, CB$red),
            border = CB$black, ylim = c(0, 1), las = 2, cex.names = 0.60,
            ylab = "AUC")
    abline(h = 0.5, lty = 3, col = CB$grey)
    text(seq_along(auc_values), auc_values + 0.06,
         sprintf("%.3f", auc_values), cex = 0.62, col = CB$black)
    mtext("C", side = 3, adj = -0.10, line = 0.5, font = 2, cex = 0.95)
    mtext("AUC under different validation designs", side = 3, adj = 0,
          line = 0.5, cex = 0.72)

    par(mar = c(3.8, 4.2, 2.2, 1.0))
    plot(c(0, 1), c(0, 1), type = "n", xlim = c(0, 1), ylim = c(0, 1),
         xlab = "Predicted probability", ylab = "Observed proportion")
    abline(0, 1, lty = 2, col = CB$grey)
    for (dataset in c("GSE70362-NP", "GSE186542")) {
      frame <- scores[scores$dataset == dataset, ]
      truth <- as.numeric(grepl("^High", frame$group))
      bins <- cut(rank(frame$score, ties.method = "first"),
                  breaks = 4, labels = FALSE)
      pred <- tapply(frame$score, bins, mean)
      obs <- tapply(truth, bins, mean)
      color <- if (dataset == "GSE70362-NP") CB$blue else CB$red
      lines(pred, obs, type = "b", pch = 21, lwd = 2.0, lty = 1,
            col = color, bg = color, cex = 0.9)
    }
    legend("topleft", legend = c("Discovery", "External"),
           col = c(CB$blue, CB$red), lwd = 2.0, lty = 1, bty = "n",
           text.col = CB$black, cex = 0.66)
    mtext("D", side = 3, adj = -0.10, line = 0.5, font = 2, cex = 0.95)
    mtext("Exploratory calibration", side = 3, adj = 0, line = 0.5,
          cex = 0.76)
  }
}

figure_6 <- function() {
  function() {
    fractions <- read_csv_utf8(file.path(RESULTS, "immune_NNLS_fractions.csv"),
                          row.names = 1, check.names = FALSE)
    tests <- read_csv_utf8(file.path(RESULTS, "immune_NNLS_group_tests.csv"),
                      check.names = FALSE)
    meta <- read_csv_utf8(file.path(RESULTS, "bulk_sample_metadata.csv"),
                     check.names = FALSE)
    meta <- meta[meta$dataset == "GSE70362-NP", ]
    rownames(meta) <- meta$gsm
    expr <- read_matrix(file.path(RESULTS, "GSE70362_NP_expression_log2.csv.gz"))

    order_idx <- order(meta$group, meta$sample_title)
    ordered <- rownames(meta)[order_idx]
    fractions <- fractions[ordered, , drop = FALSE]

    lymphoid <- grep("B cells|T cells|NK cells|Plasma", colnames(fractions))
    myeloid <- grep("Monocytes|Macrophages|Dendritic|Neutrophils",
                    colnames(fractions))
    mast_eos <- grep("Mast|Eosinophils", colnames(fractions))
    aggregate <- cbind(
      Lymphoid = rowSums(fractions[, lymphoid, drop = FALSE]),
      Myeloid = rowSums(fractions[, myeloid, drop = FALSE]),
      `Mast/eosinophil` = rowSums(fractions[, mast_eos, drop = FALSE])
    )
    aggregate <- cbind(aggregate, Other = pmax(0, 1 - rowSums(aggregate)))

    layout(matrix(c(1, 2, 3, 4), nrow = 2, byrow = TRUE))

    par(mar = c(3.8, 4.2, 2.2, 1.0))
    barplot(t(aggregate), col = c(CB$blue, CB$orange, CB$teal, CB$grey),
            border = CB$white, axes = FALSE, xlab = "",
            ylab = "Estimated fraction", names.arg = rep("", nrow(aggregate)),
            ylim = c(0, 1.25))
    axis(2, at = seq(0, 1, by = 0.25), labels = sprintf("%.2f", seq(0, 1, 0.25)),
         cex.axis = 0.65)
    low_n <- sum(grepl("^Low", meta$group[order_idx]))
    abline(v = low_n + 0.5, col = CB$black, lty = 2)
    text(1, 1.04, "Low", adj = 0, cex = 0.64, col = CB$black)
    text(nrow(aggregate), 1.04, "High", adj = 1, cex = 0.64, col = CB$black)
    legend("top", legend = colnames(aggregate),
           fill = c(CB$blue, CB$orange, CB$teal, CB$grey),
           border = NA, bty = "n", cex = 0.45, text.col = CB$black,
           horiz = TRUE, inset = c(0, 0.01))
    mtext("A", side = 3, adj = -0.10, line = 0.5, font = 2, cex = 0.95)
    mtext("Immune composition by sample", side = 3, adj = 0, line = 0.5,
          cex = 0.75)

    par(mar = c(5.5, 4.2, 2.2, 1.0))
    top <- head(tests[order(tests$p), ], 8)
    top_labels <- shorten(
      gsub("T cells follicular helper", "Tfh",
           gsub("T cells ", "T ",
                gsub("Macrophages ", "Mac ", top$cell_type))),
      16
    )
    vals <- top$difference_high_minus_low
    cols <- ifelse(vals >= 0, CB$orange, CB$blue)
    ymax <- max(abs(vals), 0.01) * 1.15
    barplot(vals, names.arg = top_labels, col = cols, border = CB$black,
            las = 2, cex.names = 0.48, ylim = c(-ymax, ymax),
            ylab = "High - low fraction")
    abline(h = 0, col = CB$grey)
    text(seq_along(vals), vals + ifelse(vals >= 0, 0.015, -0.015),
         sprintf("%.2f", vals), cex = 0.56, col = CB$black)
    mtext("B", side = 3, adj = -0.10, line = 0.5, font = 2, cex = 0.95)
    mtext("Top group differences", side = 3, adj = 0, line = 0.5,
          cex = 0.75)

    par(mar = c(3.8, 6.2, 2.2, 1.0))
    selected_cells <- head(tests$cell_type[order(tests$p)], 8)
    data <- fractions[, selected_cells, drop = FALSE]
    data <- data.frame(data, SOD2 = as.numeric(expr["SOD2", rownames(data)]),
                       check.names = FALSE)
    corr <- cor(data, method = "pearson")
    palette <- colorRampPalette(c(CB$blue, "#F7F7F7", CB$red))(100)
    image(1:ncol(corr), 1:nrow(corr), t(corr[nrow(corr):1, , drop = FALSE]),
          col = palette, zlim = c(-1, 1), axes = FALSE, xlab = "", ylab = "")
    axis(1, at = seq_len(ncol(corr)), labels = colnames(corr), las = 2,
         cex.axis = 0.42, tick = FALSE)
    axis(2, at = seq_len(nrow(corr)), labels = rev(rownames(corr)), las = 1,
         cex.axis = 0.42, tick = FALSE)
    for (i in seq_len(nrow(corr))) {
      for (j in seq_len(ncol(corr))) {
        text(j, nrow(corr) - i + 1, sprintf("%.1f", corr[i, j]),
             cex = 0.38, col = CB$black)
      }
    }
    mtext("C", side = 3, adj = -0.10, line = 0.5, font = 2, cex = 0.95)
    mtext("Pearson correlation matrix", side = 3, adj = 0, line = 0.5,
          cex = 0.75)

    par(mar = c(3.8, 4.2, 2.2, 1.0))
    sod <- as.numeric(expr["SOD2", rownames(data)])
    tfh <- fractions[, "T cells follicular helper"]
    high <- grepl("^High", meta[rownames(fractions), "group"])
    plot(sod, tfh, type = "n", xlab = "SOD2 log2 expression",
         ylab = "T follicular helper fraction")
    points(sod[!high], tfh[!high], pch = 21, cex = 1.05,
           bg = CB$blue, col = CB$black, lwd = 0.7)
    points(sod[high], tfh[high], pch = 21, cex = 1.05,
           bg = CB$orange, col = CB$black, lwd = 0.7)
    legend("topleft", legend = c("Low grade", "High grade"),
           pch = 21, pt.bg = c(CB$blue, CB$orange), col = CB$black,
           bty = "n", text.col = CB$black, cex = 0.62)
    mtext("D", side = 3, adj = -0.10, line = 0.5, font = 2, cex = 0.95)
    mtext("SOD2 and Tfh fraction", side = 3, adj = 0, line = 0.5,
          cex = 0.75)
  }
}

figure_7 <- function() {
  function() {
    cells <- read_csv_utf8(gzfile(file.path(
      RESULTS, "singlecell_targeted_cells.csv.gz"
    )), check.names = FALSE)
    features <- grep("_normalized$", colnames(cells), value = TRUE)
    x <- as.matrix(cells[, features, drop = FALSE])
    x[!is.finite(x)] <- 0
    x <- scale(x)
    pca <- prcomp(x, center = FALSE, scale. = FALSE)
    coords <- pca$x[, 1:2]

    set.seed(1)
    selected <- seq_len(nrow(cells))
    if (length(selected) > 9000) {
      selected <- sample(selected, 9000, replace = FALSE)
    }

    np_like <- as_flag(cells$NP_like)
    immune_like <- as_flag(cells$immune_like)
    other <- !(np_like | immune_like)
    sod <- cells$SOD2_normalized

    layout(matrix(c(1, 2, 3, 4), nrow = 2, byrow = TRUE))

    par(mar = c(3.8, 4.2, 2.2, 1.0))
    plot(coords[selected, 1], coords[selected, 2], type = "n",
         xlab = "PCA 1", ylab = "PCA 2")
    points(coords[selected[other[selected]], 1],
           coords[selected[other[selected]], 2],
           pch = 16, cex = 0.28, col = adjustcolor(CB$grey, 0.55))
    points(coords[selected[np_like[selected]], 1],
           coords[selected[np_like[selected]], 2],
           pch = 16, cex = 0.29, col = adjustcolor(CB$blue, 0.65))
    points(coords[selected[immune_like[selected]], 1],
           coords[selected[immune_like[selected]], 2],
           pch = 16, cex = 0.31, col = adjustcolor(CB$orange, 0.60))
    legend("topright", legend = c("NP-like", "Immune-like", "Other"),
           pch = 16, col = c(CB$blue, CB$orange, CB$grey),
           bty = "n", text.col = CB$black, cex = 0.62)
    mtext("A", side = 3, adj = -0.10, line = 0.5, font = 2, cex = 0.95)
    mtext("Marker-space PCA projection", side = 3, adj = 0, line = 0.5,
          cex = 0.76)

    par(mar = c(3.8, 4.2, 2.2, 1.0))
    sod_order <- selected[order(sod[selected])]
    vmax <- quantile(sod, 0.99, na.rm = TRUE)
    viridis <- colorRampPalette(c("#440154", "#365C8D", "#1FA187",
                                 "#9FDA3A", "#FDE725"))(100)
    index <- pmax(1, pmin(100, round(sod[sod_order] / vmax * 99) + 1))
    plot(coords[sod_order, 1], coords[sod_order, 2], type = "n",
         xlab = "PCA 1", ylab = "PCA 2")
    points(coords[sod_order, 1], coords[sod_order, 2], pch = 16,
           cex = 0.30, col = viridis[index])
    legend("topright", legend = "High SOD2", pch = 16,
           col = viridis[100], bty = "n", text.col = CB$black, cex = 0.62)
    mtext("B", side = 3, adj = -0.10, line = 0.5, font = 2, cex = 0.95)
    mtext("SOD2 expression feature map", side = 3, adj = 0, line = 0.5,
          cex = 0.76)

    par(mar = c(4.6, 6.5, 2.2, 1.0))
    groups <- list(
      `M NP-like` = sod[np_like & cells$group == "M"],
      `S NP-like` = sod[np_like & cells$group == "S"],
      `M immune` = sod[immune_like & cells$group == "M"],
      `S immune` = sod[immune_like & cells$group == "S"]
    )
    plot(seq_along(groups), rep(0, length(groups)), type = "n",
         xlim = c(0.5, 4.5), ylim = c(0, 8), xaxt = "n",
         xlab = "", ylab = "log1p normalized expression")
    axis(1, at = seq_along(groups), labels = names(groups), las = 2,
         cex.axis = 0.60)
    group_cols <- c(CB$blue, CB$cyan, CB$orange, CB$red)
    for (i in seq_along(groups)) {
      values <- groups[[i]]
      values <- values[is.finite(values)]
      density <- density(values, n = 80)
      density$y <- density$y / max(density$y) * 0.40
      polygon(c(i - density$y, rev(i + density$y)),
              c(density$x, rev(density$x)),
              col = adjustcolor(group_cols[i], 0.55),
              border = CB$black)
      points(i, median(values), pch = 21, bg = CB$white, col = CB$black)
    }
    mtext("C", side = 3, adj = -0.10, line = 0.5, font = 2, cex = 0.95)
    mtext("SOD2 in NP-like and immune-like cells", side = 3, adj = 0,
          line = 0.5, cex = 0.72)

    par(mar = c(3.8, 4.2, 2.2, 1.0))
    samples <- sort(unique(cells$sample))
    comp <- sapply(samples, function(sample) {
      frame <- cells[cells$sample == sample, ]
      c(
        NP = mean(as_flag(frame$NP_like)),
        Immune = mean(as_flag(frame$immune_like)),
        Other = mean(!(as_flag(frame$NP_like) | as_flag(frame$immune_like)))
      )
    })
    barplot(comp, col = c(CB$blue, CB$orange, CB$grey),
            border = CB$white, ylim = c(0, 1.18), names.arg = samples,
            cex.names = 0.58, ylab = "Cell proportion")
    legend("top", legend = rownames(comp),
           fill = c(CB$blue, CB$orange, CB$grey), border = NA,
           bty = "n", text.col = CB$black, cex = 0.48, horiz = TRUE,
           inset = c(0, 0.01))
    mtext("D", side = 3, adj = -0.10, line = 0.5, font = 2, cex = 0.95)
    mtext("Cell-state composition by sample", side = 3, adj = 0, line = 0.5,
          cex = 0.72)
  }
}

figure_8 <- function() {
  function() {
    data <- read_csv_utf8(file.path(RESULTS, "eqtlgen_rdat_summary.csv"),
                     check.names = FALSE)
    data$mlog <- pmin(-log10(pmax(data$top_snp_p, 1e-300)), 50)
    data$mlog[!as_flag(data$file_present)] <- 0
    data <- data[order(data$mlog), ]

    layout(matrix(c(1, 2), nrow = 1))

    par(mar = c(4.0, 5.2, 2.4, 1.0))
    threshold <- -log10(5e-8)
    max_value <- max(data$mlog, threshold) * 1.08
    plot(data$mlog, seq_len(nrow(data)), type = "n",
         xlim = c(0, max_value), ylim = c(0.5, nrow(data) + 0.5),
         yaxt = "n", xlab = "-log10 top-SNP P", ylab = "")
    axis(2, at = seq_len(nrow(data)), labels = data$gene, las = 1,
         cex.axis = 0.64, tick = FALSE)
    segments(0, seq_len(nrow(data)), data$mlog, seq_len(nrow(data)),
             col = CB$grey, lwd = 1.3)
    point_col <- ifelse(data$mlog >= 50, CB$red,
                        ifelse(data$mlog >= threshold, CB$orange, CB$grey))
    points(data$mlog, seq_len(nrow(data)), pch = 21, cex = 0.95,
           bg = point_col, col = CB$black, lwd = 0.6)
    abline(v = threshold, lty = 2, col = CB$red, lwd = 1.1)
    text(threshold + 0.4, nrow(data) - 0.2, "P = 5 x 10^-8",
         adj = c(0, 1), cex = 0.58, col = CB$black)
    labels <- ifelse(data$mlog >= 50, ">50", sprintf("%.1f", data$mlog))
    text(data$mlog + 0.4, seq_len(nrow(data)), labels, cex = 0.52,
         adj = c(0, 0.5), col = CB$black)
    mtext("A", side = 3, adj = -0.10, line = 0.5, font = 2, cex = 0.95)
    mtext("Top-SNP significance in eQTLGen-derived models", side = 3,
          adj = 0, line = 0.5, cex = 0.72)

    par(mar = c(4.0, 7.0, 2.4, 1.0))
    stages <- c(
      `Final candidate genes` = 14,
      `eQTLGen model files` = sum(as_flag(data$file_present)),
      `Top SNP P<5e-8` = sum(data$top_snp_p < 5e-8),
      `Complete MR-ready data` = 0,
      `Formal MR analyses` = 0
    )
    cols <- c(CB$blue, CB$teal, CB$orange, CB$red, CB$grey)
    barplot(rev(stages), horiz = TRUE, names.arg = rev(names(stages)),
            col = rev(cols), border = CB$black, xlim = c(0, 16),
            las = 1, cex.names = 0.60, xlab = "Genes or analyses")
    text(rev(stages) + 0.35, seq_along(stages), rev(stages),
         cex = 0.62, adj = c(0, 0.5), col = CB$black)
    mtext(
      "Formal MR not executed: incomplete SNP-level inputs.",
      side = 1, line = 3.0, adj = 0, cex = 0.52, col = CB$black
    )
    mtext("B", side = 3, adj = -0.10, line = 0.5, font = 2, cex = 0.95)
    mtext("MR execution gate", side = 3, adj = 0, line = 0.5, cex = 0.76)
  }
}

figure_7_full <- function() {
  function() {
    cells <- read_csv_utf8(gzfile(file.path(
      RESULTS, "singlecell_full_cells.csv.gz"
    )), check.names = FALSE)
    composition <- read_csv_utf8(file.path(
      RESULTS, "singlecell_full_composition.csv"
    ), check.names = FALSE)
    tests <- read_csv_utf8(file.path(
      RESULTS, "singlecell_full_NP_tests.csv"
    ), check.names = FALSE)

    cell_types <- sort(unique(cells$cell_type))
    cell_colors <- c(
      CB$blue, CB$orange, CB$teal, CB$red, CB$magenta, CB$cyan, CB$grey
    )[seq_along(cell_types)]
    names(cell_colors) <- cell_types

    layout(matrix(c(1, 2, 3, 4), nrow = 2, byrow = TRUE))

    par(mar = c(3.8, 4.2, 2.2, 1.0))
    plot(cells$UMAP1, cells$UMAP2, type = "n", xlab = "UMAP 1",
         ylab = "UMAP 2")
    for (cell_type in cell_types) {
      subset <- cells[cells$cell_type == cell_type, ]
      points(subset$UMAP1, subset$UMAP2, pch = 16, cex = 0.25,
             col = adjustcolor(cell_colors[cell_type], 0.65))
    }
    legend("topright", legend = cell_types, pch = 16,
           col = unname(cell_colors), bty = "n", cex = 0.48,
           text.col = CB$black)
    mtext("A", side = 3, adj = -0.10, line = 0.5, font = 2, cex = 0.95)
    mtext("Harmony-integrated cell states", side = 3, adj = 0, line = 0.5,
          cex = 0.76)

    par(mar = c(3.8, 4.2, 2.2, 1.0))
    ordered <- order(cells$SOD2_normalized)
    viridis <- colorRampPalette(c("#440154", "#365C8D", "#1FA187",
                                 "#9FDA3A", "#FDE725"))(100)
    vmax <- quantile(cells$SOD2_normalized, 0.99, na.rm = TRUE)
    index <- pmax(1, pmin(100, round(cells$SOD2_normalized[ordered] / vmax * 99) + 1))
    plot(cells$UMAP1[ordered], cells$UMAP2[ordered], type = "n",
         xlab = "UMAP 1", ylab = "UMAP 2")
    points(cells$UMAP1[ordered], cells$UMAP2[ordered], pch = 16,
           cex = 0.27, col = viridis[index])
    legend("topright", legend = "High SOD2", pch = 16,
           col = viridis[100], bty = "n", text.col = CB$black, cex = 0.60)
    mtext("B", side = 3, adj = -0.10, line = 0.5, font = 2, cex = 0.95)
    mtext("SOD2 expression across cell states", side = 3, adj = 0, line = 0.5,
          cex = 0.74)

    par(mar = c(4.6, 4.8, 2.2, 1.0))
    np_cells <- cells[cells$cell_type == "NP-like", ]
    groups <- list(
      M = np_cells$SOD2_normalized[np_cells$group == "M"],
      S = np_cells$SOD2_normalized[np_cells$group == "S"]
    )
    plot(seq_along(groups), c(0, 0), type = "n", xlim = c(0.5, 2.5),
         ylim = c(0, max(np_cells$SOD2_normalized, na.rm = TRUE) * 1.05),
         xaxt = "n", xlab = "", ylab = "SOD2 log-normalized expression")
    axis(1, at = 1:2, labels = c("M", "S"), cex.axis = 0.72)
    violin_cols <- c(CB$blue, CB$red)
    for (i in seq_along(groups)) {
      values <- groups[[i]][is.finite(groups[[i]])]
      density <- density(values, n = 80)
      density$y <- density$y / max(density$y) * 0.38
      polygon(c(i - density$y, rev(i + density$y)),
              c(density$x, rev(density$x)),
              col = adjustcolor(violin_cols[i], 0.55),
              border = CB$black)
      points(i, median(values), pch = 21, bg = CB$white, col = CB$black)
    }
    test_row <- tests[tests$feature == "SOD2_mean", ]
    p_text <- if (nrow(test_row)) {
      sprintf("P = %.3f", test_row$p[1])
    } else {
      "P unavailable"
    }
    text(1.5, max(np_cells$SOD2_normalized, na.rm = TRUE) * 0.98,
         p_text, cex = 0.68, col = CB$black)
    mtext("C", side = 3, adj = -0.10, line = 0.5, font = 2, cex = 0.95)
    mtext("SOD2 in NP-like cells, M versus S", side = 3, adj = 0,
          line = 0.5, cex = 0.74)

    par(mar = c(4.2, 4.8, 2.2, 1.0))
    matrix <- xtabs(fraction ~ sample + cell_type, data = composition)
    matrix <- matrix[, colnames(matrix) %in% cell_types, drop = FALSE]
    barplot(t(matrix), col = unname(cell_colors[colnames(matrix)]),
            border = CB$white, ylim = c(0, 1.2), names.arg = rownames(matrix),
            cex.names = 0.58, las = 2, ylab = "Cell fraction")
    legend("top", legend = colnames(matrix), fill = unname(cell_colors[colnames(matrix)]),
           border = NA, horiz = TRUE, bty = "n", cex = 0.42,
           text.col = CB$black, inset = c(0, 0.01))
    mtext("D", side = 3, adj = -0.10, line = 0.5, font = 2, cex = 0.95)
    mtext("Cell-state composition by sample", side = 3, adj = 0, line = 0.5,
          cex = 0.74)
  }
}

figure_8_virtual <- function() {
  function() {
    perturbation <- read_csv_utf8(file.path(
      RESULTS, "virtual_SOD2_program_perturbation.csv"
    ), check.names = FALSE)
    signature <- read_csv_utf8(file.path(
      RESULTS, "virtual_SOD2_association_signature.csv"
    ), check.names = FALSE)
    candidates <- read_csv_utf8(file.path(
      RESULTS, "virtual_candidate_drugs.csv"
    ), check.names = FALSE)

    layout(matrix(c(1, 2, 2, 3, 3, 3), nrow = 2, byrow = TRUE))

    par(mar = c(5.0, 4.6, 2.2, 1.0))
    plot(seq_len(nrow(perturbation)), perturbation$knockdown_delta, type = "n",
         ylim = range(c(perturbation$knockdown_delta, perturbation$overexpression_delta)),
         xaxt = "n", xlab = "", ylab = "Predicted score change")
    abline(h = 0, col = CB$grey)
    points(seq_len(nrow(perturbation)), perturbation$knockdown_delta,
           pch = 21, bg = CB$blue, col = CB$black, cex = 1.2)
    points(seq_len(nrow(perturbation)), perturbation$overexpression_delta,
           pch = 21, bg = CB$red, col = CB$black, cex = 1.2)
    axis(1, at = seq_len(nrow(perturbation)), labels = perturbation$program,
         las = 2, cex.axis = 0.50)
    legend("topright", legend = c("Virtual knockdown", "Virtual overexpression"),
           pch = 21, pt.bg = c(CB$blue, CB$red), col = CB$black, bty = "n",
           text.col = CB$black, cex = 0.60)
    mtext("A", side = 3, adj = -0.10, line = 0.5, font = 2, cex = 0.95)
    mtext("Program-level virtual perturbation", side = 3, adj = 0, line = 0.5,
          cex = 0.72)

    par(mar = c(3.8, 6.0, 2.2, 1.0))
    positive <- head(signature[order(-signature$pooled_spearman_rho), ], 8)
    negative <- head(signature[order(signature$pooled_spearman_rho), ], 8)
    top <- rbind(positive, negative)
    top <- top[order(top$pooled_spearman_rho), ]
    barplot(top$pooled_spearman_rho, horiz = TRUE, names.arg = top$gene,
            las = 1, col = ifelse(top$pooled_spearman_rho > 0, CB$orange, CB$blue),
            border = CB$black, cex.names = 0.50, xlab = "Pooled correlation with SOD2")
    abline(v = 0, col = CB$black)
    mtext("B", side = 3, adj = -0.10, line = 0.5, font = 2, cex = 0.95)
    mtext("Leading genes associated with SOD2 in NP-like cells",
          side = 3, adj = 0, line = 0.5, cex = 0.68)

    par(mar = c(4.8, 5.5, 2.2, 1.0))
    candidates <- candidates[order(candidates$best_adjusted_p, decreasing = TRUE), ]
    score <- -log10(pmax(candidates$best_adjusted_p, 1e-80))
    barplot(score, horiz = TRUE, names.arg = candidates$compound, las = 1,
            col = CB$teal, border = CB$black, cex.names = 0.58,
            xlab = "-log10 adjusted enrichment P")
    mtext("C", side = 3, adj = -0.10, line = 0.5, font = 2, cex = 0.95)
    mtext("Exploratory L1000 drug reprioritization", side = 3, adj = 0,
          line = 0.5, cex = 0.72)
  }
}

save_figure(
  "Figure_01_study_workflow", 6.9, 4.37, figure_1(),
  "Study design and evidence audit"
)
save_figure(
  "Figure_02_bulk_expression", 6.9, 5.18, figure_2(),
  "Bulk expression landscape of GSE70362"
)
save_figure(
  "Figure_03_gene_overlap_enrichment_PPI", 6.9, 5.18, figure_3(),
  "Mitochondrial senescence genes and functional context"
)
save_figure(
  "Figure_04_machine_learning", 6.9, 5.29, figure_4(),
  "Feature selection and classification instability"
)
save_figure(
  "Figure_05_external_validation", 6.9, 5.18, figure_5(),
  "External validation of the exploratory classifier"
)
save_figure(
  "Figure_06_immune_infiltration", 6.9, 5.29, figure_6(),
  "Exploratory LM22 immune infiltration"
)
save_figure(
  "Figure_07_singlecell_localization", 6.9, 5.35, figure_7_full(),
  "Harmony-integrated single-cell landscape in GSE165722"
)
save_figure(
  "Figure_08_virtual_perturbation", 6.9, 5.0, figure_8_virtual(),
  "Exploratory virtual SOD2 perturbation and drug reprioritization"
)
save_figure(
  "Supplementary_Figure_S1_MR_feasibility", 6.9, 4.37, figure_8(),
  "Conditional Mendelian randomization feasibility audit"
)

writeLines(
  capture.output(sessionInfo()),
  file.path(ROOT, "figures", "r_session_info.txt")
)
cat("Generated 8 R-native figures in SVG, PNG, and PDF formats.\n")

