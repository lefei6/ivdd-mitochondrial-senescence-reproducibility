root <- Sys.getenv("PAPER_R_ROOT", unset = getwd())
results <- file.path(root, "results")
png_dir <- file.path(root, "figures", "png")
pdf_dir <- file.path(root, "figures", "pdf")
svg_dir <- file.path(root, "figures", "svg")
dir.create(png_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(pdf_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(svg_dir, recursive = TRUE, showWarnings = FALSE)

read_csv <- function(path) {
  read.csv(path, check.names = FALSE, fileEncoding = "UTF-8-BOM")
}

draw <- function() {
  validation <- read_csv(file.path(results, "MTHFD2_multi_cohort_validation.csv"))
  single <- read_csv(file.path(results, "MTHFD2_singlecell_tests.csv"))
  perturbation <- read_csv(file.path(results, "MTHFD2_virtual_perturbation.csv"))
  communication <- read_csv(file.path(results, "MTHFD2_epithelial_myeloid_communication.csv"))

  par(
    family = "sans",
    bg = "white",
    fg = "black",
    col.axis = "black",
    col.lab = "black",
    col.main = "black",
    las = 1,
    cex = 0.72,
    lwd = 0.9,
    mgp = c(2.1, 0.55, 0)
  )
  layout(matrix(c(1, 2, 3, 4), nrow = 2, byrow = TRUE))
  par(oma = c(0, 0, 2.2, 0))

  par(mar = c(4.1, 5.0, 2.3, 1))
  available <- validation[tolower(as.character(validation$available)) == "true", ]
  plot(
    available$log2FC, seq_len(nrow(available)),
    type = "n", xlim = c(-0.5, 0.5), ylim = c(0.5, nrow(available) + 0.5),
    yaxt = "n", xlab = "MTHFD2 log2 fold change", ylab = ""
  )
  abline(v = 0, col = "#BBBBBB")
  segments(0, seq_len(nrow(available)), available$log2FC, seq_len(nrow(available)),
           col = "#CC3311", lwd = 2)
  points(available$log2FC, seq_len(nrow(available)), pch = 21, cex = 1.2,
         bg = "#CC3311", col = "black")
  axis(2, at = seq_len(nrow(available)), labels = available$cohort,
       las = 1, cex.axis = 0.65)
  text(available$log2FC, seq_len(nrow(available)) + 0.16,
       sprintf("P=%.3f", available$p), cex = 0.60, col = "black")
  mtext("A", side = 3, adj = -0.10, line = 0.5, font = 2, cex = 0.95)
  mtext("Multi-cohort MTHFD2 validation", side = 3, adj = 0, line = 0.5, cex = 0.76)

  par(mar = c(5.2, 6.0, 2.3, 1))
  single <- single[order(single$p), ]
  y <- seq_len(nrow(single))
  x <- single$difference_M_minus_S
  plot(x, y, type = "n", xlim = range(c(-0.5, 0.7, x)),
       ylim = c(0.5, nrow(single) + 0.5), yaxt = "n",
       xlab = "MTHFD2 difference, M minus S", ylab = "")
  abline(v = 0, col = "#BBBBBB")
  segments(0, y, x, y, col = ifelse(x >= 0, "#EE7733", "#0077BB"), lwd = 2)
  points(x, y, pch = 21, cex = 1.1, bg = ifelse(x >= 0, "#EE7733", "#0077BB"),
         col = "black")
  axis(2, at = y, labels = single$cell_type, las = 1, cex.axis = 0.52)
  mtext("B", side = 3, adj = -0.10, line = 0.5, font = 2, cex = 0.95)
  mtext("Single-cell MTHFD2 differences", side = 3, adj = 0, line = 0.5, cex = 0.72)

  par(mar = c(5.0, 4.8, 2.3, 1))
  programs <- perturbation$program
  kd <- perturbation$knockdown_mean - perturbation$observed_mean
  oe <- perturbation$overexpression_mean - perturbation$observed_mean
  plot(seq_along(programs), kd, type = "n", ylim = range(c(kd, oe)),
       xaxt = "n", xlab = "", ylab = "Predicted score change")
  abline(h = 0, col = "#BBBBBB")
  points(seq_along(programs), kd, pch = 21, cex = 1.2, bg = "#0077BB", col = "black")
  points(seq_along(programs), oe, pch = 21, cex = 1.2, bg = "#CC3311", col = "black")
  axis(1, at = seq_along(programs), labels = programs, las = 2, cex.axis = 0.48)
  legend("topright", legend = c("Virtual knockdown", "Virtual overexpression"),
         pch = 21, pt.bg = c("#0077BB", "#CC3311"), col = "black",
         bty = "n", cex = 0.55, text.col = "black")
  mtext("C", side = 3, adj = -0.10, line = 0.5, font = 2, cex = 0.95)
  mtext("MTHFD2 virtual perturbation", side = 3, adj = 0, line = 0.5, cex = 0.72)

  par(mar = c(5.0, 7.5, 2.3, 1))
  communication <- communication[order(communication$p), ]
  y <- seq_len(nrow(communication))
  x <- communication$difference_M_minus_S
  plot(x, y, type = "n", xlim = range(c(-2.4, 1.8, x)),
       ylim = c(0.5, nrow(communication) + 0.5), yaxt = "n",
       xlab = "Communication difference (M minus S)", ylab = "")
  abline(v = 0, col = "#BBBBBB")
  segments(0, y, x, y, col = ifelse(x >= 0, "#EE7733", "#0077BB"), lwd = 2)
  points(x, y, pch = 21, cex = 1.0, bg = ifelse(x >= 0, "#EE7733", "#0077BB"),
         col = "black")
  axis(2, at = y, labels = paste0(communication$ligand, "-", communication$receptors),
       las = 1, cex.axis = 0.48)
  mtext("D", side = 3, adj = -0.10, line = 0.5, font = 2, cex = 0.95)
  mtext("Epithelial/NP-like to myeloid communication", side = 3, adj = 0, line = 0.5,
        cex = 0.68)

  mtext("MTHFD2 multi-cohort and exploratory mechanistic analysis",
        outer = TRUE, side = 3, line = 0.45, cex = 1.18, font = 2, col = "black")
}

stem <- "Supplementary_Figure_S2_MTHFD2_pipeline"
png(file.path(png_dir, paste0(stem, ".png")), width = 6.9, height = 5.6,
    units = "in", res = 300, bg = "white")
draw()
dev.off()
svglite::svglite(file.path(svg_dir, paste0(stem, ".svg")), width = 6.9, height = 5.6)
draw()
dev.off()
pdf(file.path(pdf_dir, paste0(stem, ".pdf")), width = 6.9, height = 5.6)
draw()
dev.off()
cat("Wrote", stem, "\n")
