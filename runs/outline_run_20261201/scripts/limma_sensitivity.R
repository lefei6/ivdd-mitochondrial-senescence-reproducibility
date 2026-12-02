root <- Sys.getenv("PAPER_R_ROOT", unset = getwd())
results <- file.path(root, "results")
library(limma)

run_limma <- function(expression_file, metadata_file, dataset, group_column, gene_set_file) {
  expression <- read.csv(
    gzfile(file.path(results, expression_file)),
    row.names = 1,
    check.names = FALSE
  )
  metadata <- read.csv(
    file.path(results, metadata_file),
    check.names = FALSE,
    fileEncoding = "UTF-8-BOM"
  )
  metadata <- metadata[metadata$dataset == dataset, , drop = FALSE]
  if (group_column == "count_column") {
    metadata$count_column <- c(
      "NP_control_1_count", "NP_control_2_count", "NP_control_3_count",
      "NP_degenerated_1_count", "NP_degenerated_2_count",
      "NP_degenerated_3_count"
    )
  }
  samples <- intersect(metadata[[group_column]], colnames(expression))
  metadata <- metadata[match(samples, metadata[[group_column]]), , drop = FALSE]
  expression <- as.matrix(expression[, samples, drop = FALSE])
  high <- grepl("^High", metadata$group)
  design <- model.matrix(~ high)
  fit <- eBayes(lmFit(expression, design), trend = TRUE, robust = TRUE)
  table <- topTable(fit, coef = 2, number = Inf, sort.by = "P")
  table$gene <- rownames(table)
  candidates <- read.csv(
    file.path(results, gene_set_file),
    check.names = FALSE,
    fileEncoding = "UTF-8-BOM"
  )$gene
  candidate_table <- table[table$gene %in% candidates, ]
  write.csv(
    table,
    file.path(results, paste0(dataset, "_limma_all_genes.csv")),
    row.names = FALSE
  )
  write.csv(
    candidate_table,
    file.path(results, paste0(dataset, "_limma_candidates.csv")),
    row.names = FALSE
  )
  c(
    dataset = dataset,
    genes = nrow(table),
    DEGs = sum(abs(table$logFC) > 0.5 & table$adj.P.Val < 0.05),
    MSR_DEGs = sum(abs(candidate_table$logFC) > 0.5 & candidate_table$adj.P.Val < 0.05)
  )
}

summary_rows <- list(
  run_limma(
    "GSE70362_NP_expression_log2.csv.gz",
    "bulk_sample_metadata.csv",
    "GSE70362-NP",
    "gsm",
    "mitocarta_hagr_overlap.csv"
  ),
  run_limma(
    "GSE186542_expression_log2CPM.csv.gz",
    "bulk_sample_metadata.csv",
    "GSE186542",
    "count_column",
    "mitocarta_hagr_overlap.csv"
  )
)
write.csv(
  do.call(rbind, summary_rows),
  file.path(results, "limma_sensitivity_summary.csv"),
  row.names = FALSE
)
print(do.call(rbind, summary_rows))
