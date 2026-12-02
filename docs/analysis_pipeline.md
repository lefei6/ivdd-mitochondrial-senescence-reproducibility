# Analysis pipeline

1. Audit GEO tissue, donor, grouping, platform, and matrix annotations.
2. Construct the MitoCarta3.0-CellAge intersection and the prespecified HAGR extension.
3. Run gene-wise Welch tests with Benjamini-Hochberg correction in GSE70362.
4. Compare results with external GSE186542 and evaluate effect-direction concordance.
5. Select features with LASSO, random forest importance, and SVM-RFE.
6. Evaluate apparent performance, repeated cross-validation, donor-grouped nested validation, permutation, and leave-one-donor-out sensitivity.
7. Run GO, KEGG, and Reactome enrichment for all, upregulated, and downregulated DEGs.
8. Estimate LM22 immune fractions by non-negative least squares and evaluate differences with permutation testing.
9. Process GSE165722, perform sample-level pseudobulk comparisons, and evaluate marker-based NP-like and immune-like cells.
10. Audit eQTLGen and FinnGen resources without claiming formal Mendelian randomization when SNP-level instruments are incomplete.

All negative and null findings are retained in `runs/outline_run_20261201/results/`.

