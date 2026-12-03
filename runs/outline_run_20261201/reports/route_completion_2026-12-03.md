# Route completion audit

## Closure status

- Reproducibility question: closed as a negative audit.
- Single-cell network and CMap: completed as exploratory analyses.
- Docking: pose-validation loop closed with cofactor-complete 7EHJ
  (J49 redocking RMSD 1.89 Angstrom).
- Short MD: topology assembly check completed for 40,385 particles, but the
  available OpenMM build exposed only the Reference platform and a production
  benchmark did not complete within a practical runtime; no trajectory is
  reported.
- Real cell, animal, and human NP tissue validation: not closed; no
  experimental data were generated or fabricated.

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
   - 7EHJ chain A was used with NAD.
   - Post-validation scores: quercetin -8.902, curcumin -8.778,
     resveratrol -8.477, metformin -4.501, native J49 -9.279 kcal/mol.
   - Native J49 redocking gave a 1.89 Å heavy-atom RMSD and passed the
     prespecified <2 Å criterion.
   - A 5TC4 run without NAD remained a failed sensitivity analysis
     (L34 RMSD 2.32 Å).
   - Docking remains exploratory evidence of pose ranking only, not target
     engagement.

## Explicitly not completed

- No validated cofactor-complete receptor preparation.
- No short explicit-solvent molecular-dynamics trajectory; the available
  OpenMM platform was not practical for production.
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
- `results/MTHFD2_docking_7EHJ_scores.csv`
- `results/MTHFD2_docking_validation.csv`
- `results/MTHFD2_docking_protocol.md`
- `results/MTHFD2_short_MD_protocol.md`
- `scripts/prepare_7ehj_receptor.py`
- `scripts/run_7ehj_docking.ps1`
- `scripts/run_7ehj_short_md.py`

