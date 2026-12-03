# Figure Package

All final figures are generated with R 4.6.2 as editable SVG files, 300 DPI PNG renderings, and single-page PDF files.

| Figure | PNG | PDF | Main data source |
|---|---|---|---|
| 1 | `png/Figure_01_study_workflow.png` | `pdf/Figure_01_study_workflow.pdf` | Study audit and experiment plan |
| 2 | `png/Figure_02_bulk_expression.png` | `pdf/Figure_02_bulk_expression.pdf` | GSE70362 expression and DEG tables |
| 3 | `png/Figure_03_gene_overlap_enrichment_PPI.png` | `pdf/Figure_03_gene_overlap_enrichment_PPI.pdf` | Gene sets, Enrichr, STRING |
| 4 | `png/Figure_04_machine_learning.png` | `pdf/Figure_04_machine_learning.pdf` | GSE70362, ML feature selection, sample scores |
| 5 | `png/Figure_05_external_validation.png` | `pdf/Figure_05_external_validation.pdf` | GSE186542 and model performance |
| 6 | `png/Figure_06_immune_infiltration.png` | `pdf/Figure_06_immune_infiltration.pdf` | GSE70362 and LM22 NNLS estimates |
| 7 | `png/Figure_07_singlecell_localization.png` | `pdf/Figure_07_singlecell_localization.pdf` | Harmony-integrated GSE165722 single-cell table |
| 8 | `png/Figure_08_virtual_perturbation.png` | `pdf/Figure_08_virtual_perturbation.pdf` | SOD2 association, virtual perturbation, and L1000 results |
| 9 | `png/Figure_09_network_docking_validation.png` | `pdf/Figure_09_network_docking_validation.pdf` | scTenifoldKnk, 7EHJ docking, and validation roadmap |
| S1 | `png/Supplementary_Figure_S1_MR_feasibility.png` | `pdf/Supplementary_Figure_S1_MR_feasibility.pdf` | eQTLGen RDat audit |
| S2 | `png/Supplementary_Figure_S2_MTHFD2_pipeline.png` | `pdf/Supplementary_Figure_S2_MTHFD2_pipeline.pdf` | MTHFD2 multi-cohort validation, virtual perturbation, and communication analysis |

## Rendering

- Scripts: `scripts/generate_figures_r.R` and `scripts/generate_figure9.R`
- Script SHA-256: `c75ef9419cffbf865607f0cd67d7c56e1a8b0c0f32516f365862abfec7a389bf`
- Runtime: R 4.6.2 (`C:/CodexR`), native base graphics
- SVG renderer: R `svglite`, editable text elements and vector geometry
- PNG renderer: R `png()`, 2,070 px nominal width at 300 DPI
- PDF renderer: R `pdf()`, single-page 6.9-inch layout
- Session details: `figures/r_session_info.txt`
- Palette: colorblind-safe blue, orange, teal, red, magenta, and grey

## Figure/Table Trace

```yaml
figure_table_trace:
  - artifact_id: fig-1
    source_data: {dataset_id: run_manifest, file: reports/00_experiment_plan.md}
    transformation: {script: scripts/generate_figures_r.R, hash: c75ef9419cffbf865607f0cd67d7c56e1a8b0c0f32516f365862abfec7a389bf}
    caption_claim: Data sources and final analysis roles
    limitations: ["Schematic; no statistical estimate"]
  - artifact_id: fig-2
    source_data: {dataset_id: GSE70362, file: results/GSE70362_NP_all_DEGs.csv}
    transformation: {script: scripts/generate_figures_r.R, hash: c75ef9419cffbf865607f0cd67d7c56e1a8b0c0f32516f365862abfec7a389bf}
    caption_claim: Bulk expression heterogeneity and differential landscape
    limitations: ["Volcano uses a deterministic subsample of non-significant points"]
  - artifact_id: fig-3
    source_data: {dataset_id: GSE70362_and_gene_sets, file: results/enrichment_summary.csv}
    transformation: {script: scripts/generate_figures_r.R, hash: c75ef9419cffbf865607f0cd67d7c56e1a8b0c0f32516f365862abfec7a389bf}
    caption_claim: Candidate overlap and functional context
    limitations: ["KEGG panel displays nominal terms only because none survived FDR"]
  - artifact_id: fig-4
    source_data: {dataset_id: GSE70362, file: results/ML_feature_selection.csv}
    transformation: {script: scripts/generate_figures_r.R, hash: c75ef9419cffbf865607f0cd67d7c56e1a8b0c0f32516f365862abfec7a389bf}
    caption_claim: Feature selection and instability of classification
    limitations: ["ROC curves are shown for illustration and are not the primary grouped nested estimate"]
  - artifact_id: fig-5
    source_data: {dataset_id: GSE186542, file: results/ML_sample_scores.csv}
    transformation: {script: scripts/generate_figures_r.R, hash: c75ef9419cffbf865607f0cd67d7c56e1a8b0c0f32516f365862abfec7a389bf}
    caption_claim: External discrimination is below chance
    limitations: ["Three samples per group", "Calibration is exploratory"]
  - artifact_id: fig-6
    source_data: {dataset_id: GSE70362_LM22, file: results/immune_NNLS_fractions.csv}
    transformation: {script: scripts/generate_figures_r.R, hash: c75ef9419cffbf865607f0cd67d7c56e1a8b0c0f32516f365862abfec7a389bf}
    caption_claim: Exploratory immune composition and SOD2 correlations
    limitations: ["NNLS is not standard CIBERSORT", "No immune difference survived FDR"]
  - artifact_id: fig-7
    source_data: {dataset_id: GSE165722, file: results/singlecell_full_cells.csv.gz}
    transformation: {script: scripts/generate_figures_r.R, hash: c75ef9419cffbf865607f0cd67d7c56e1a8b0c0f32516f365862abfec7a389bf}
    caption_claim: SOD2 localization across Harmony-integrated cell states
    limitations: ["Four samples per group", "Cell-state composition is descriptive"]
  - artifact_id: fig-8
    source_data: {dataset_id: GSE165722_and_L1000, file: results/virtual_SOD2_program_perturbation.csv}
    transformation: {script: scripts/generate_figures_r.R, hash: c75ef9419cffbf865607f0cd67d7c56e1a8b0c0f32516f365862abfec7a389bf}
    caption_claim: Exploratory SOD2 perturbation and drug reprioritization
    limitations: ["Regression counterfactual, not experimental perturbation", "No causal drug effect"]
  - artifact_id: fig-9
    source_data: {dataset_id: scTenifoldKnk_and_7EHJ, file: results/scTenifoldKnk_summary.csv}
    transformation: {script: scripts/generate_figure9.R, hash: 53e847d29e947871e26d317357731db92a1340601f63c407c01b68f04053838d}
    caption_claim: Shared network sensitivity and cofactor-complete docking validation
    limitations: ["Two knockouts converge on the same genes", "Docking does not establish target engagement", "No MD trajectory"]
```





