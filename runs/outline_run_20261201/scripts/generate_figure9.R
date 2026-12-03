#!/usr/bin/env Rscript

# Figure 9: perturbation, docking audit, and validation roadmap.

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

read_result <- function(name) {
  read.csv(file.path(RESULTS, name), check.names = FALSE, fileEncoding = "UTF-8-BOM")
}

draw_figure <- function() {
  mthfd2 <- read_result("scTenifoldKnk_MTHFD2_diffRegulation.csv")
  sod2 <- read_result("scTenifoldKnk_SOD2_diffRegulation.csv")
  docking <- read_result("MTHFD2_docking_7EHJ_scores.csv")

  sig_m <- mthfd2[mthfd2$p.adj < 0.05, c("gene", "distance", "direction")]
  sig_s <- sod2[sod2$p.adj < 0.05, c("gene", "distance", "direction")]
  shared <- sort(intersect(sig_m$gene, sig_s$gene))

  layout(matrix(c(1, 2, 3, 4), nrow = 2, byrow = TRUE))
  par(
    family = "sans",
    bg = CB$white,
    fg = CB$black,
    col.axis = CB$black,
    col.lab = CB$black,
    las = 1,
    cex = 0.72,
    lwd = 0.9,
    mgp = c(2.1, 0.55, 0)
  )

  # A. FDR-significant network perturbations
  par(mar = c(5.0, 4.7, 2.4, 1.0))
  all_sig <- rbind(
    data.frame(knockout = "MTHFD2", sig_m, check.names = FALSE),
    data.frame(knockout = "SOD2", sig_s, check.names = FALSE)
  )
  all_sig <- all_sig[all_sig$gene != all_sig$knockout, ]
  all_sig$distance_1e6 <- all_sig$distance * 1e6
  ord <- order(all_sig$knockout, all_sig$distance_1e6)
  all_sig <- all_sig[ord, ]
  labels <- paste0(all_sig$gene, " (", all_sig$knockout, ")")
  cols <- ifelse(all_sig$knockout == "MTHFD2", CB$blue, CB$orange)
  barplot(
    all_sig$distance_1e6,
    names.arg = labels,
    horiz = TRUE,
    las = 1,
    col = cols,
    border = CB$black,
    cex.names = 0.62,
    xlab = "Network distance (x 10^-6)"
  )
  abline(v = 0, col = CB$black)
  mtext("A", side = 3, adj = -0.10, line = 0.5, font = 2, cex = 0.95)
  mtext("FDR-significant downstream genes", side = 3, adj = 0, line = 0.5,
        cex = 0.78)

  # B. Shared downstream genes and direction
  par(mar = c(0.7, 0.7, 2.4, 0.7))
  plot.new()
  plot.window(xlim = c(0, 10), ylim = c(0, 10))
  rect(0.3, 7.0, 3.2, 9.1, border = CB$blue, lwd = 2.0)
  text(1.75, 8.45, "MTHFD2 knockout", cex = 0.72, font = 2)
  text(1.75, 7.65, "3 FDR-significant genes", cex = 0.62)
  rect(6.8, 7.0, 9.7, 9.1, border = CB$orange, lwd = 2.0)
  text(8.25, 8.45, "SOD2 knockout", cex = 0.72, font = 2)
  text(8.25, 7.65, "3 FDR-significant genes", cex = 0.62)

  node_y <- c(4.8, 2.8)
  node_labels <- c("FN1", "CTGF")
  node_dirs <- c("down", "down")
  for (i in seq_along(node_labels)) {
    rect(3.8, node_y[i] - 0.65, 6.2, node_y[i] + 0.65,
         border = CB$red, lwd = 1.8)
    text(5.0, node_y[i] + 0.20, node_labels[i], cex = 0.82, font = 2)
    text(5.0, node_y[i] - 0.35,
         paste("shared;", node_dirs[i]), cex = 0.60)
    arrows(3.2, 7.1, 4.1, node_y[i] + 0.3,
           length = 0.06, col = CB$blue, lwd = 1.2)
    arrows(6.8, 7.1, 5.9, node_y[i] + 0.3,
           length = 0.06, col = CB$orange, lwd = 1.2)
  }
  text(5.0, 0.8,
       "Shared network sensitivity; not target-specific causal evidence",
       cex = 0.56, col = CB$black)
  mtext("B", side = 3, adj = 0, line = 1.35, font = 2, cex = 0.95)
  mtext("Convergent downstream response", side = 3, adj = 0, line = 0.5,
        cex = 0.78)

  # C. Exploratory docking scores
  par(mar = c(5.0, 5.9, 2.4, 1.0))
  docking <- docking[order(docking$vina_score_kcal_mol), ]
  labels <- docking$native_ligand
  values <- docking$vina_score_kcal_mol
  cols <- ifelse(labels == "J49", CB$grey, CB$teal)
  reference_score <- values[labels == "J49"][1]
  barplot(
    values,
    names.arg = labels,
    horiz = TRUE,
    las = 1,
    col = cols,
    border = CB$black,
    cex.names = 0.60,
    xlab = "Vina score (kcal/mol)",
    xlim = c(min(values) * 1.12, 0)
  )
  abline(v = reference_score, lty = 2, col = CB$red)
  text(reference_score + 0.08, 0.55, "native J49", adj = c(0, 0),
       cex = 0.52, col = CB$red)
  text(-7.3, 0.35,
       "NAD included; J49 redocking RMSD 1.89 A (pass)",
       adj = c(0, 0), cex = 0.48)
  mtext("C", side = 3, adj = -0.10, line = 0.5, font = 2, cex = 0.95)
  mtext("Cofactor-complete MTHFD2 docking", side = 3, adj = 0, line = 0.5,
        cex = 0.78)

  # D. Experimental validation roadmap
  par(mar = c(0.7, 0.7, 2.4, 0.7))
  plot.new()
  plot.window(xlim = c(0, 10), ylim = c(0, 10))
  stages <- c(
    "Cross-cohort\nreproducibility",
    "Single-cell\nregulatory network",
    "Virtual knockout /\noverexpression",
    "NP-like to myeloid\ncommunication",
    "CMap and docking /\nshort MD",
    "Cell, animal and\nhuman NP validation"
  )
  ypos <- seq(8.7, 1.1, length.out = length(stages))
  for (i in seq_along(stages)) {
    col <- if (i <= 2) CB$blue else if (i <= 4) CB$teal else CB$orange
    rect(1.2, ypos[i] - 0.52, 8.7, ypos[i] + 0.52,
         border = col, lwd = 1.3)
    text(4.95, ypos[i], stages[i], cex = 0.60, font = 2)
    if (i < length(stages)) {
      arrows(4.95, ypos[i] - 0.53, 4.95, ypos[i + 1] + 0.53,
             length = 0.05, col = CB$black, lwd = 1.0)
    }
  }
  mtext("D", side = 3, adj = 0, line = 1.35, font = 2, cex = 0.95)
  mtext("Validation roadmap", side = 3, adj = 0, line = 0.5,
        cex = 0.78)
}

png(
  file.path(FIG_PNG, "Figure_09_network_docking_validation.png"),
  width = 6.9, height = 5.4, units = "in", res = 300, bg = CB$white
)
draw_figure()
dev.off()

svglite::svglite(
  file.path(FIG_SVG, "Figure_09_network_docking_validation.svg"),
  width = 6.9, height = 5.4, bg = CB$white
)
draw_figure()
dev.off()

pdf(
  file.path(FIG_PDF, "Figure_09_network_docking_validation.pdf"),
  width = 6.9, height = 5.4, bg = CB$white, useDingbats = FALSE
)
draw_figure()
dev.off()

cat("Generated Figure 9 in PNG, SVG, and PDF formats.\n")
