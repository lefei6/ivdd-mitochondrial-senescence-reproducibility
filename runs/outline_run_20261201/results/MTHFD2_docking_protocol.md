# MTHFD2 molecular docking audit

The exploratory 5TC4 run was superseded by a cofactor-complete 7EHJ run.
Both are retained below so that the failed and passing validation checks
remain auditable.

## 7EHJ primary docking and validation

The human MTHFD2 structure 7EHJ contains chain A, NAD, and native ligand J49.
Chain A was retained with NAD and without waters or phosphate. The J49
crystal pose was used only as the redocking reference and was removed from
the receptor. Protein preparation and atom typing used Meeko. The grid was
centered at X=-53.783, Y=29.115, Z=19.604 Angstrom with dimensions
24 x 24 x 24 Angstrom.

J49 was redocked with AutoDock Vina 1.2.7 at exhaustiveness 32. The
heavy-atom RMSD after bond-aware graph mapping and rigid-body alignment was
1.8886 Angstrom, which passed the prespecified <2 Angstrom criterion. The
primary receptor therefore includes NAD and has a passing native-ligand
redocking check.

The post-validation Vina scores were:

| Compound | Vina score (kcal/mol) |
|---|---:|
| J49 | -9.279 |
| Quercetin | -8.902 |
| Curcumin | -8.778 |
| Resveratrol | -8.477 |
| Metformin | -4.501 |

These scores are still docking rankings, not measured binding affinities,
cellular target engagement, or evidence of efficacy.

## 5TC4 sensitivity docking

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

The 7EHJ run satisfies the docking-validation check, whereas the 5TC4 run
does not. Neither run establishes target engagement, selectivity, cellular
activity, or therapeutic efficacy. Short molecular dynamics is still
required to assess complex stability. The docking outputs should be
reported with the receptor identifier, cofactor treatment, grid, and
redocking RMSD.

