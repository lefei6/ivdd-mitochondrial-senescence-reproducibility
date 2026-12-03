# Perspective Review Report (Peer Reviewer 3)

## Reviewer identity

Cross-disciplinary perspective: computational pharmacology, translational biomarker development, and single-cell systems biology. Confidence: 4/5. Calibration status: `NOT_CALIBRATED`.

## Overall recommendation

**Minor Revision after correction.**

The paper now avoids the main translational overclaim: it does not present an apparent AUC, a virtual perturbation, a connectivity-map hit, or a docking candidate as clinical evidence. Its practical value lies in showing that donor-aware validation and cross-cohort direction testing reject a nominally strong bioinformatics signature.

## Assumption audit

- The manuscript no longer assumes that high SOD2 expression is necessarily protective.
- The counterintuitive virtual-perturbation direction is explicitly attributed to possible adaptation, cell-state composition, or reverse causation.
- The paper does not assume that MTHFD2 is a valid target after its bulk validation failed.
- Drug reprioritization is treated as class-filtered hypothesis generation.
- Formal MR and docking are not substituted with weaker computational claims.

## Corrections completed

- Reduced the Introduction from six prose paragraphs to the requested four.
- Reworded sample-level NP-like fractions correctly.
- Unified the single-cell label to “proliferating erythroid-like.”
- Made the MTHFD2 negative validation result explicit in Discussion.
- Added incremental clinical-value and sampling-feasibility requirements.
- Clarified that virtual perturbation does not demonstrate protection or damage.
- Clarified that Figure 8 contains class-filtered candidate compounds, not an unrestricted drug ranking.

## Practical impact

The paper provides a useful translational warning: high apparent performance in a small bulk cohort can disappear under donor-aware and external validation. For clinical development, a future marker would need to add information beyond MRI and Pfirrmann grading, use obtainable NP samples, and be validated prospectively. A bioinformatics score alone is not sufficient.

## Stakeholder and implementation considerations

- Clinicians need incremental diagnostic information over existing imaging.
- Patients bear the burden of sample collection; assays must justify that burden.
- Laboratories need standardized thresholds and preanalytical procedures.
- Drug candidates require target-engagement and safety data before translational claims.
- Data reuse must preserve public-data governance and transparent reporting.

## Cross-disciplinary opportunities

- Integrate pharmacogenomics and mitochondrial redox pharmacology to test whether SOD2-associated programs are modifiable.
- Use perturbation atlases or experimental CRISPR screens rather than relying only on observational virtual models.
- Apply compositional-data methods to immune and single-cell proportions.
- Use colocalization and full instrument-level MR before making causal genetic claims.
- Validate communication predictions with ligand blockade or receptor perturbation.

## Remaining limitations

- No independent prospective NP cohort.
- No real SOD2 or MTHFD2 knockdown/overexpression.
- No experimental target engagement, docking, or molecular dynamics.
- CMap/L1000 results are not drug efficacy evidence.
- The epithelial-like communication analysis is a marker-score proxy because no distinct epithelial cluster exists.

## Figure and numerical consistency

- Main figures 1–8 match the current Results narrative.
- Table 1–4 and Supplementary Figures S1–S2 are cited.
- AUC, cell counts, proportions, and virtual-perturbation values match the generated result files.
- Reference review was excluded as instructed.
