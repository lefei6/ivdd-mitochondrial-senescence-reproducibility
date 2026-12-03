# MTHFD2 short molecular-dynamics protocol

## Status

No molecular-dynamics trajectory is reported in the manuscript. The 7EHJ
docking pose passed native-ligand redocking, but a validated ligand topology
was not available in this run. This file defines the minimum reproducible MD
experiment required before a structural-stability claim is made.

An OpenMM/OpenFF topology-assembly check was completed for the 7EHJ
protein-NAD-quercetin complex with TIP3P solvent (40,385 particles). The
installed OpenMM build exposed only the Reference platform, and a short
production benchmark did not complete within a practical runtime. No
trajectory or stability metric is therefore reported.

## System

- Receptor: MTHFD2 7EHJ chain A with NAD.
- Ligand: quercetin, the highest-scoring non-native candidate in the
  7EHJ docking run.
- Starting pose: Vina mode 1, with the ligand coordinates taken directly from
  the cofactor-complete docking output.

## Force field and preparation

- Protein: Amber14SB or an explicitly reported equivalent.
- Cofactor and ligand: GAFF2/OpenFF parameters generated from the chemical
  graph, with partial charges and atom types written to the topology file.
- Water: TIP3P in a periodic dodecahedral or rectangular box with at least
  12 Å between solute and box faces.
- Ions: neutralize the system and add 150 mM NaCl.
- Minimize until the maximum force is below 1000 kJ mol-1 nm-1, then
  equilibrate under NVT and NPT conditions.

## Production settings

- Three independent replicates with different random seeds.
- Langevin thermostat at 300 K; Monte Carlo barostat at 1 bar.
- 2 fs time step with hydrogen-bond constraints.
- Particle-mesh Ewald electrostatics and a 10 Å nonbonded cutoff.
- 20 ns per replicate as the minimum short-run target; extend to 100 ns if
  the ligand RMSD or protein backbone RMSD does not plateau.

## Metrics

- Protein backbone RMSD.
- Ligand heavy-atom RMSD after receptor alignment.
- Per-residue RMSF.
- Radius of gyration.
- Solvent-accessible surface area.
- Hydrogen-bond occupancy for the ligand and key pocket residues.
- Contact persistence for NAD and ligand-binding residues.

## Acceptance criteria

Report the trajectory only if the protein fold remains stable, the ligand
does not leave the intended pocket, and the replicate RMSD trends are
consistent. Docking scores, MD stability, and cellular target engagement are
separate evidence levels. A stable MD trajectory would not by itself prove
MTHFD2 inhibition or a therapeutic effect.

## Required inputs before execution

1. A validated ligand topology and charge set for quercetin.
2. A validated NAD topology compatible with the selected protein force field.
3. An explicitly recorded protonation state for all ionizable residues.
4. A computing environment with the chosen MD engine and analysis tools.

