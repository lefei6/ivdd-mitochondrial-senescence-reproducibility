# Cross-cohort reproducibility of mitochondrial senescence signatures in intervertebral disc degeneration

This repository contains the analysis code, aggregate result tables, citation audit, and publication figures for a reproducibility-focused study of mitochondrial senescence-related transcriptional signatures in human nucleus pulposus (NP) degeneration.

## Main findings

- The expanded MitoCarta3.0-HAGR candidate set contained 68 genes.
- Only `SOD2` met the primary mitochondrial senescence-related differential-expression threshold in GSE70362.
- Apparent model discrimination was high, but donor-grouped nested validation reduced the mean AUC to 0.623 and external discrimination in GSE186542 was 0.444.
- Across 62 genes measured in both cohorts, direction concordance was 51.6%.
- Immune-cell differences did not survive multiple-testing correction.
- No stable SOD2 difference was detected in NP-like single cells.
- scTenifoldKnk knockout of MTHFD2 or SOD2 produced only three FDR-significant genes per run; FN1 and CTGF were shared downstream, consistent with shared network sensitivity rather than target-specific causality.
- NP-like/fibroblast-like-to-myeloid ligand–receptor comparisons were not significant.
- CMap retained quercetin, resveratrol, metformin, and curcumin as exploratory compounds.
- Cofactor-complete docking against 7EHJ included NAD and passed J49 native-ligand redocking (heavy-atom RMSD 1.89 Å, <2 Å). The 5TC4 run without NAD failed validation and is retained as a sensitivity analysis.
- Formal Mendelian randomization was not performed because complete SNP-level instruments were unavailable.

## Repository contents

- `runs/outline_run_20261201/scripts/`: Python analysis code and native R figure-generation code.
- `runs/outline_run_20261201/results/`: derived gene sets, differential-expression tables, model outputs, consistency analyses, immune estimates, and single-cell summaries.
- `runs/outline_run_20261201/results/MTHFD2_short_MD_protocol.md`: prespecified short-MD protocol; no MD trajectory is reported.
- `runs/outline_run_20261201/figures/`: final editable SVG files, 300 dpi PNG files, PDF files, manifests, and the R session record.
- `runs/outline_run_20261201/reports/`: experiment plan and concise result report.
- `Figure_01_study_workflow.svg` through `Figure_09_network_docking_validation.svg`: top-level copies of the editable publication figures.
- `paper1_experimental_validation_protocol.docx` and its PDF: prospective cell, animal, and human NP validation protocol; this is not a record of completed experiments.
- `docs/`: data-source notes, analysis order, and citation/DOI audit.

The Word manuscript, PDF manuscript, raw third-party data, downloaded software caches, and local runtime dependencies are intentionally excluded from the public repository.

## Data availability

The primary data are public GEO series: GSE70362, GSE186542, GSE56081, GSE124272, GSE150408, GSE23130, and GSE165722. Gene sets and external summary resources include MitoCarta3.0, Human Ageing Genomic Resources, LM22, eQTLGen-derived models, and FinnGen release 13. See `docs/data_sources.md` for details.

Raw data are not redistributed because of size and third-party access conditions. The repository includes processed aggregate results sufficient to audit the reported tables and figures.

## Software

- Python 3.14.10
- NumPy 2.5.5, pandas 3.1.2, SciPy 1.18.1, scikit-learn 1.9.1
- R 4.6.2 with base graphics and `svglite`

See `requirements.txt` and `runs/outline_run_20261201/figures/r_session_info.txt`.

## Reproduction overview

Run commands from `runs/outline_run_20261201` after restoring the public inputs described in `docs/data_sources.md`.

```powershell
python scripts/build_gene_sets.py
python scripts/prepare_bulk_data.py
python scripts/differential_analysis.py
python scripts/machine_learning.py
python scripts/machine_learning_grouped.py
python scripts/cross_dataset_consistency.py
python scripts/robustness_permutation.py
python scripts/bulk_grade_trends.py
python scripts/enrichr_analysis.py
python scripts/immune_deconvolution_exploratory.py
python scripts/immune_permutation_tests.py
python scripts/singlecell_targeted_analysis.py
python scripts/singlecell_sensitivity.py
python scripts/singlecell_grade_trends.py
Rscript scripts/run_sctenifold_knockout.R
Rscript scripts/generate_figure9.R
powershell -ExecutionPolicy Bypass -File scripts/run_7ehj_docking.ps1
python scripts/summarize_7ehj_scores.py
python scripts/run_7ehj_short_md.py
python scripts/check_eqtlgen_availability.py
python scripts/inspect_eqtlgen_rdat.py
python scripts/validate_redocking_rmsd.py
```

Regenerate figures with:

```powershell
Rscript scripts/generate_figures_r.R
```

The R script writes editable SVG, 300 dpi PNG, and vector PDF files.

The scTenifoldKnk workflow requires R and the `scTenifoldKnk` package. The
7EHJ docking audit records the NAD-complete receptor preparation, grid,
scores, and passing native-ligand redocking check. The 5TC4 run is retained
as a failed sensitivity analysis. Short molecular dynamics is not reported
because the available OpenMM build exposed only the Reference platform and a
production benchmark did not complete within a practical runtime. The
included MD script documents the topology-assembly and production settings.

## Interpretation

The analyses are reported as a reproducibility study rather than a validated diagnostic-model study. Donor-aware validation and cross-cohort direction analysis are central to the interpretation.

