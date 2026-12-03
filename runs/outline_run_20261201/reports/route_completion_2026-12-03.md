# Route completion audit

## Completed computational steps

1. **Cross-cohort reproducibility**
   - MTHFD2 was not differential in GSE70362 or GSE186542.
   - GSE56081 lacked MTHFD2 in the reduced matrix.
   - No MTHFD2 signal survived the limma sensitivity analysis.

2. **Single-cell regulatory network**
   - scTenifoldKnk was run on a 3,001-gene NP-like representation.
   - MTHFD2 knockout: three FDR-significant genes.
   - SOD2 knockout: three FDR-significant genes.
   - Both knockouts shared FN1 and CTGF, with predicted downregulation.
   - The convergence is described as shared network sensitivity, not
     target-specific causal regulation.

3. **Virtual perturbation**
   - Regression-based counterfactual knockdown and overexpression were
     available for SOD2 and MTHFD2.
   - These are not CellOracle or experimental perturbations.

4. **NP-like/fibroblast-like to myeloid communication**
   - Nine candidate ligand–receptor pairs were tested.
   - No pair reached significance; nominal P values ranged from 0.128 to
     0.376.
   - The epithelial-like proxy analysis is retained only as a negative
     sensitivity analysis.

5. **CMap prioritization**
   - Quercetin, resveratrol, metformin, and curcumin remained after class
     filtering.
   - These are hypothesis-generating candidates, not validated MTHFD2 or
     SOD2 drugs.

6. **Docking audit**
   - 5TC4 chain A was used without NAD.
   - Provisional scores: curcumin -8.081, quercetin -7.564, resveratrol
     -7.113, metformin -4.249, native L34 -9.313 kcal/mol.
   - Native L34 redocking gave a 2.32 Å heavy-atom RMSD and failed the
     prespecified <2 Å criterion.
   - Docking remains provisional and is not presented as evidence of
     target engagement.

## Explicitly not completed

- No validated cofactor-complete receptor preparation.
- No short explicit-solvent molecular-dynamics trajectory.
- No experimental cell, animal, or human NP tissue results.

The experimental plan is provided separately as
`paper1_experimental_validation_protocol.docx`; it must not be interpreted as
completed laboratory evidence.

## Main artifacts

- `manuscript_source.md`
- `paper1_word_manuscript.docx`
- `paper1_word_manuscript.pdf`
- `paper1_supplementary_materials.docx`
- `paper1_supplementary_materials.pdf`
- `paper1_experimental_validation_protocol.docx`
- `Figure_09_network_docking_validation.svg`
- `results/scTenifoldKnk_MTHFD2_diffRegulation.csv`
- `results/scTenifoldKnk_SOD2_diffRegulation.csv`
- `results/MTHFD2_docking_scores.csv`
- `results/MTHFD2_docking_validation.csv`
- `results/MTHFD2_docking_protocol.md`

