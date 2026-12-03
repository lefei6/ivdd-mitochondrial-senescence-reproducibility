# Domain Review Report (Peer Reviewer 2)

## Reviewer identity

Domain expertise: intervertebral disc degeneration, senescence, mitochondrial biology, and single-cell transcriptomics. Confidence: 4/5. Calibration status: `NOT_CALIBRATED`.

## Overall assessment

The manuscript presents a coherent domain narrative: mitochondrial senescence markers are not transportable across cohorts, and oxidative-stress or single-cell signals remain exploratory. The figures match the reported results after the corrections below. The paper does not overclaim a diagnostic or causal role for SOD2, MTHFD2, virtual perturbation, or drug reprioritization.

Recommendation after correction: **Minor Revision**.

## Strengths

- Tissue and donor provenance are explicitly audited before biological interpretation.
- The study distinguishes bulk severity validation from normal-versus-disease validation.
- SOD2 is discussed as a possible redox component rather than a validated diagnostic marker.
- Cross-cohort direction analysis directly addresses biological transportability.
- Single-cell results are interpreted at the sample level and include multiple-testing correction.
- Virtual perturbation and L1000 results are labeled exploratory.

## Corrections completed

- Clarified that 18.6% and 28.5% are mean sample-level NP-like fractions, not pooled cell percentages.
- Renamed the ambiguous “proliferating/erythroid” population as “proliferating erythroid-like.”
- Added a domain caveat that lower SOD2 predicting lower oxidative-stress scores contradicts the canonical antioxidant role and may reflect adaptation, cell-state composition, or reverse causation.
- Corrected the Figure 8 drug panel description to indicate class-filtered mitochondrial/metabolic and anti-inflammatory candidates.
- Added to Supplementary Figure S2 that GSE56081 could not be assessed because MTHFD2 was absent from its reduced matrix.

## Remaining domain limitations

- No separate endothelial cell cluster was recovered in the data-driven annotation.
- No distinct epithelial cluster was present in GSE165722; the “epithelial-like” communication analysis is therefore a marker-score proxy, not an established cell lineage.
- SOD2 being higher in severe NP-like cells may represent a compensatory antioxidant response, but this cannot be resolved from cross-sectional transcriptomes.
- MTHFD2 does not validate in the assessable bulk cohorts and therefore remains supplementary.
- CMap/L1000, docking, and molecular dynamics cannot establish target engagement or disease-modifying efficacy.
- Experimental validation remains necessary for senescence, SASP, matrix, and mitochondrial phenotypes.

## Figure and number consistency

- Figure 1: dataset roles match Table 1 and Methods.
- Figure 2: DEG and expression claims match GSE70362 results.
- Figure 3: overlap, enrichment, and PPI claims match the corresponding tables.
- Figure 4: selection frequencies and AUC values match the model outputs.
- Figure 5: naive-model AUC 0.111 and nested-model external AUC 0.444 are correctly separated.
- Figure 6: immune differences are described as nominal and non-significant after correction.
- Figure 7: cell counts, state number, SOD2 values, and NP-fraction interpretation match the single-cell outputs.
- Figure 8: virtual perturbation and class-filtered drug candidates are described as exploratory.
- Supplementary Figure S1 and S2 match the MR and MTHFD2 analyses, respectively.

## Reference review

Per the user's instruction, references and DOI metadata were excluded from this Reviewer 2 audit.
