# MTHFD2 validation, virtual perturbation, communication, and repurposing

## Multi-cohort validation

- GSE70362: log2 fold change −0.03, nominal P=0.868, adjusted P=7.94.
- GSE186542: log2 fold change −0.16, nominal P=0.810, adjusted P=3.96.
- GSE56081: MTHFD2 was not present in the available reduced matrix and could not be assessed.
- Limma sensitivity analysis also did not identify MTHFD2 as a DEG.

Conclusion: MTHFD2 does not show reproducible bulk differential expression across the assessable nucleus pulposus cohorts.

## Single-cell analysis

Among 21,401 quality-controlled cells, MTHFD2 was lower in severe macrophage and NP-like populations, but no cell-state comparison survived FDR correction:

- NP-like: M=0.39, S=0.78, P=0.057, adjusted P=0.134.
- Macrophage: M=0.56, S=0.92, P=0.016, adjusted P=0.111.
- Myeloid-like: M=0.25, S=0.64, P=0.161.

## Virtual perturbation

The sample-adjusted model associated MTHFD2 with one-carbon metabolism, oxidative-stress, and senescence/SASP programs:

- One-carbon metabolism: coefficient 0.131, adjusted P<0.001.
- Oxidative stress: coefficient 0.027, adjusted P=0.001.
- Senescence/SASP: coefficient 0.041, adjusted P<0.001.
- Matrix catabolic: adjusted P=0.614.

Virtual knockdown of MTHFD2 decreased the one-carbon and oxidative program scores. Virtual overexpression produced the opposite direction. These are model-based predictions.

## Epithelial/NP-like to myeloid communication

No distinct epithelial cluster was present, so an epithelial-like score was derived from EPCAM, KRT8/18/19, CDH1, CLDN4, and CLDN7. Communication was compared between epithelial/NP-like senders and myeloid receivers. None of nine ligand-receptor pairs was significant:

- FN1-CD44: P=0.128.
- CXCL8-CXCR1/CXCR2: P=0.182.
- IL6-IL6R/IL6ST: P=0.191.
- Other tested pairs: P≥0.244.

## CMap

The MTHFD2 virtual knockout signature was queried against Drug Perturbations from GEO. Top terms included azacitidine, diclofenac, deferasirox, doxycycline, Bisphenol A, and experimental compounds. These results reflect broad stress/proliferation programs and are not evidence of MTHFD2 binding or disease efficacy.

## Docking and molecular dynamics

Candidate MTHFD2 structures include RCSB entries 7EHM, 7EHV, 7EHJ, and 5TC4. Docking and MD were not executed because:

- The CMap candidates are not MTHFD2-specific ligands.
- A receptor protonation state, cofactor treatment, and binding-site definition require experimental or structural curation.
- The available environment lacks a complete AutoDock Vina/Meeko/OpenMM preparation pipeline.

A valid future docking/MD study should:

1. Select an experimentally determined human MTHFD2 structure with a defined active site.
2. Remove crystallographic waters and define NADP/THF cofactor handling.
3. Prepare protonation states and receptor PDBQT files.
4. Dock a filtered compound panel with AutoDock Vina/GNINA.
5. Run 100–500 ns MD in OpenMM/GROMACS with triplicate seeds.
6. Calculate RMSD, RMSF, radius of gyration, hydrogen-bond occupancy, and MM-PBSA/MM-GBSA.
7. Validate binding with SPR/ITC or cellular target-engagement experiments.

