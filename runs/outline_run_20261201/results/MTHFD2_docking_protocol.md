# MTHFD2 molecular docking audit

## Target preparation

The exploratory docking run used the human MTHFD2 crystal structure 5TC4.
Chain A was retained. The NAD cofactor was omitted from the receptor because
the available preparation pipeline did not preserve a validated cofactor
parameter set. Protein protonation, atom typing, and PDBQT conversion were
performed with the local Meeko/OpenBabel workflow. The scoring box was
centered at X=98.442, Y=18.795, Z=0.010 Angstrom with dimensions
26 x 26 x 26 Angstrom.

## Ligand preparation

Curcumin, quercetin, resveratrol, metformin, and the native ligand L34 were
converted to PDBQT with RDKit and Meeko. AutoDock Vina 1.2.7 was run with
exhaustiveness 32, eight CPU workers, and a fixed random seed. The reported
score is the best Vina affinity from mode 1.

## Redocking validation

Native L34 was redocked into the same 5TC4 receptor using the same box. The
heavy-atom RMSD was calculated after restoring bond orders from the ideal
ligand template and aligning the docked pose to the crystallographic pose
with a proper rigid-body transform. The minimum heavy-atom RMSD was
2.3204 Angstrom, which failed the prespecified <2 Angstrom redocking
criterion.

## Interpretation

The compound scores are provisional. They are not evidence of MTHFD2
target engagement, selectivity, cellular activity, or therapeutic efficacy.
The failed redocking check and the omission of NAD limit structural
interpretation. A subsequent study should use a cofactor-complete receptor,
an independently validated ligand parameterization, and repeated redocking
with explicit RMSD reporting before docking is described as validated.

