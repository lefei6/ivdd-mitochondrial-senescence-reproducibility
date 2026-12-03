.libPaths(c("C:/CodexR/library", .libPaths()))
suppressPackageStartupMessages(library(scTenifoldKnk))

root <- Sys.getenv("PAPER_R_ROOT", unset = getwd())
counts_file <- file.path(root, "work", "NP_hvg_counts.csv.gz")
results_dir <- file.path(root, "results")

counts <- read.csv(
  gzfile(counts_file),
  row.names = 1,
  check.names = FALSE
)
counts <- as.matrix(counts)

run_ko <- function(gene) {
  message("Running virtual knockout: ", gene)
  result <- scTenifoldKnk(
    countMatrix = counts,
    gKO = gene,
    transcriptomeWide = FALSE,
    qc = FALSE,
    nc_nNet = 10,
    nc_nCells = 500,
    nc_nComp = 3,
    nc_scaleScores = TRUE,
    nc_symmetric = FALSE,
    nc_q = 0.9,
    td_K = 3,
    ma_method = "manifold",
    dr_empiricalNull = FALSE,
    dr_direction = TRUE,
    dr_directionRegressLibSize = TRUE,
    nCores = min(8, parallel::detectCores()),
    seed = 20261203
  )
  diff <- as.data.frame(result$diffRegulation)
  diff$knockout <- gene
  write.csv(
    diff,
    file.path(results_dir, paste0("scTenifoldKnk_", gene, "_diffRegulation.csv")),
    row.names = FALSE
  )
  data.frame(
    knockout = gene,
    genes_tested = nrow(diff),
    significant_genes = sum(diff$p.value < 0.05, na.rm = TRUE),
    significant_adjusted = sum(diff$p.adj < 0.05, na.rm = TRUE),
    top_gene = diff$gene[1],
    top_distance = diff$distance[1]
  )
}

summary_rows <- rbind(run_ko("MTHFD2"), run_ko("SOD2"))
write.csv(
  summary_rows,
  file.path(results_dir, "scTenifoldKnk_summary.csv"),
  row.names = FALSE
)
print(summary_rows)
