# Methodology Review Report (Peer Reviewer 1)

## Reviewer identity

Biomedical bioinformatics and statistical reproducibility reviewer. Confidence: 4/5. Calibration status: `NOT_CALIBRATED`.

## Overall assessment

The revised manuscript is methodologically coherent and now reports its principal negative finding without forcing a positive diagnostic narrative. The donor-aware nested validation, limma sensitivity analysis, full single-cell reconstruction, correction for multiple testing, and explicit separation of exploratory virtual results from causal evidence are appropriate. The remaining concerns are limitations of available data and unperformed experimental validation rather than unresolved arithmetic or citation errors.

Recommendation after correction: **Minor Revision**, conditional on author metadata and journal-specific formatting.

## Strengths

- Data provenance and tissue-role auditing are explicit.
- Donor-grouped nested validation is used instead of relying on apparent performance.
- Limma sensitivity confirms that the primary SOD2 result is method-dependent.
- Single-cell analysis now includes normalization, HVG selection, PCA, Harmony, UMAP, Leiden clustering, and sample-level comparisons.
- Virtual perturbation and L1000 results are labeled exploratory.
- Data/code availability and 49 verified DOIs are provided.

## Corrections completed

- Corrected Figure 5 panel B from the nested-external AUC of 0.444 to the naive six-gene AUC of 0.111.
- Clarified that 0.444 belongs to the donor-grouped nested final model.
- Corrected the GSE186542 SOD2 wording so an adjusted P=0.082 is not described as meeting FDR significance.
- Standardized P values to three decimal places when P≥0.001.
- Corrected reference 22 to its DOI-verified single author, Liu L.
- Replaced the outdated “targeted single-cell analysis” wording with Harmony-integrated analysis.
- Added confidence intervals to Table 3.
- Added explicit disclosure that doublet removal was not performed.
- Replaced broad, unfiltered drug hits with a clearly described class-filtered exploratory candidate set.

## Remaining methodological limitations

- GSE186542 contains only three samples per group.
- Immune deconvolution uses NNLS rather than standard CIBERSORT.
- Single-cell annotation is marker-based, and doublet removal was not performed.
- Virtual perturbation and drug repurposing are correlational and hypothesis-generating.
- Formal MR and validated docking/MD remain infeasible with the present inputs.
- Author names, affiliations, CRediT roles, and funding require author completion.

## Figure and table audit

- Figures cited: 1–8, each cited in Results or Discussion.
- Main tables cited: 1–4, each linked to the corresponding Results section.
- Supplementary figures S1–S2 are described in the manuscript and supplement.
- No orphan figure or table reference was found.

## Reference and DOI audit

- 49 journal-article references.
- 49/49 DOIs resolved through the DOI Handle API.
- In-text references and reference-list entries match.
- First appearance follows 1–49.
- Maximum of two references per citation group.
