#!/usr/bin/env python3
"""Run a short exploratory all-atom MD simulation of the 7EHJ-MTHFD2 complex.

This is deliberately labelled exploratory. The ligand and NAD templates use
OpenFF 2.0.0 with Gasteiger starting charges; a production study should use
independently validated partial charges and three independent replicates.
"""

from __future__ import annotations

import csv
import os
from pathlib import Path

import numpy as np
from openff.toolkit import Molecule
from openmm import (
    LangevinMiddleIntegrator,
    MonteCarloBarostat,
    Platform,
    unit,
)
from openmm.app import (
    DCDReporter,
    HBonds,
    Modeller,
    PDBFile,
    Simulation,
    StateDataReporter,
)
from openmmforcefields.generators import SystemGenerator


ROOT = Path(__file__).absolute().parents[1]
WORK = ROOT / "work"
RESULTS = ROOT / "results"
STEPS = int(os.environ.get("PAPER_MD_STEPS", "5000"))
SEED = int(os.environ.get("PAPER_MD_SEED", "20261203"))
USE_SOLVENT = os.environ.get("PAPER_MD_NO_SOLVENT", "0") != "1"
MIN_STEPS = int(os.environ.get("PAPER_MD_MIN_STEPS", "500"))


def first_molecule(path: Path):
    molecule = Molecule.from_file(str(path))
    return molecule[0] if isinstance(molecule, list) else molecule


def kabsch_rmsd(reference: np.ndarray, mobile: np.ndarray) -> float:
    reference_centered = reference - reference.mean(axis=0)
    mobile_centered = mobile - mobile.mean(axis=0)
    u, _, vt = np.linalg.svd(mobile_centered.T @ reference_centered)
    correction = np.sign(np.linalg.det(u @ vt))
    rotation = u @ np.diag([1.0, 1.0, correction]) @ vt
    aligned = mobile_centered @ rotation
    return float(
        np.sqrt(np.mean(np.sum((aligned - reference_centered) ** 2, axis=1)))
    )


def main() -> None:
    ligand = first_molecule(WORK / "ligands" / "quercetin_7EHJ_docked.sdf")
    nad = first_molecule(WORK / "NAD_ideal.sdf")
    ligand.assign_partial_charges("gasteiger")
    nad.assign_partial_charges("gasteiger")

    protein_pdb = PDBFile(str(WORK / "7EHJ_protein_fixed.pdb"))
    nad_pdb = PDBFile(str(WORK / "7EHJ_NAD_A_unique.pdb"))
    ligand_pdb = PDBFile(str(WORK / "ligands" / "quercetin_pose1.pdb"))

    modeller = Modeller(protein_pdb.topology, protein_pdb.positions)
    modeller.add(nad_pdb.topology, nad_pdb.positions)
    modeller.add(ligand_pdb.topology, ligand_pdb.positions)

    generator = SystemGenerator(
        forcefields=["amber14-all.xml", "amber14/tip3p.xml"],
        small_molecule_forcefield="openff-2.0.0",
        molecules=[ligand, nad],
        forcefield_kwargs={
            "constraints": HBonds,
            "rigidWater": True,
            "removeCMMotion": False,
        },
    )
    if USE_SOLVENT:
        modeller.addSolvent(
            generator.forcefield,
            model="tip3p",
            padding=1.0 * unit.nanometer,
            ionicStrength=0.15 * unit.molar,
        )
    generator.barostat = MonteCarloBarostat(
        1.0 * unit.bar, 300.0 * unit.kelvin, 25
    )
    system = generator.create_system(modeller.topology)

    integrator = LangevinMiddleIntegrator(
        300.0 * unit.kelvin,
        1.0 / unit.picosecond,
        0.002 * unit.picoseconds,
    )
    try:
        platform = Platform.getPlatformByName("CPU")
        properties = {"Threads": str(min(8, os.cpu_count() or 1))}
    except Exception:
        platform = Platform.getPlatformByName("Reference")
        properties = {}
    simulation = Simulation(
        modeller.topology, system, integrator, platform, properties
    )
    simulation.context.setPositions(modeller.positions)
    simulation.minimizeEnergy(maxIterations=MIN_STEPS)

    residue_names = {residue.name for residue in modeller.topology.residues()}
    if "LIG" not in residue_names:
        raise RuntimeError("LIG residue was not preserved in the MD topology")

    ligand_indices = [
        atom.index
        for atom in modeller.topology.atoms()
        if atom.residue.name == "LIG" and atom.element.symbol != "H"
    ]
    ca_indices = [
        atom.index
        for atom in modeller.topology.atoms()
        if atom.residue.name not in {"NAD", "LIG"} and atom.name == "CA"
    ]

    RESULTS.mkdir(parents=True, exist_ok=True)
    dcd_path = RESULTS / "MTHFD2_quercetin_7EHJ_short_MD.dcd"
    log_path = RESULTS / "MTHFD2_quercetin_7EHJ_short_MD.log"
    simulation.reporters.append(DCDReporter(str(dcd_path), 250))
    simulation.reporters.append(
        StateDataReporter(
            str(log_path),
            250,
            step=True,
            potentialEnergy=True,
            temperature=True,
            volume=True,
            speed=True,
            separator="\t",
        )
    )

    initial = simulation.context.getState(getPositions=True).getPositions(
        asNumpy=True
    ).value_in_unit(unit.nanometer)
    initial_ligand = initial[ligand_indices]
    initial_ca = initial[ca_indices]

    simulation.step(STEPS)

    final = simulation.context.getState(getPositions=True).getPositions(
        asNumpy=True
    ).value_in_unit(unit.nanometer)
    ligand_rmsd = kabsch_rmsd(initial_ligand, final[ligand_indices])
    ca_rmsd = kabsch_rmsd(initial_ca, final[ca_indices])

    with (RESULTS / "MTHFD2_quercetin_7EHJ_short_MD_summary.csv").open(
        "w", newline="", encoding="utf-8"
    ) as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "target",
                "ligand",
                "forcefield",
                "steps",
                "timestep_ps",
                "seed",
                "ligand_heavy_atom_rmsd_nm",
                "protein_CA_rmsd_nm",
                "trajectory",
            ]
        )
        writer.writerow(
            [
                "7EHJ",
                "Quercetin",
                "Amber14SB + OpenFF-2.0.0 + TIP3P",
                STEPS,
                "0.002",
                SEED,
                f"{ligand_rmsd:.6f}",
                f"{ca_rmsd:.6f}",
                str(dcd_path.relative_to(ROOT)),
            ]
        )

    print(
        f"Completed {STEPS} steps (~{STEPS * 0.002:.2f} ps); "
        f"ligand RMSD={ligand_rmsd:.4f} nm, CA RMSD={ca_rmsd:.4f} nm"
    )


if __name__ == "__main__":
    main()
