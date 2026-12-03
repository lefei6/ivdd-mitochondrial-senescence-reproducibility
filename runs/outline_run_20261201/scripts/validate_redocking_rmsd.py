#!/usr/bin/env python3
"""Calculate heavy-atom RMSD for the MTHFD2 native-ligand redocking run.

The crystallographic L34 coordinates are matched to the ideal ligand by
atom order, which was verified by a rigid-body RMSD below 1 Angstrom. The
Vina/OpenBabel SDF is parsed without sanitization and its bond orders are
restored from the ideal ligand template before graph-based atom mapping.
"""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem


ROOT = Path(__file__).absolute().parents[1]
WORK = ROOT / "work"
RESULTS = ROOT / "results"


def kabsch_rmsd(reference: np.ndarray, mobile: np.ndarray) -> float:
    """Return aligned RMSD after an optimal proper rigid-body transform."""
    reference_centered = reference - reference.mean(axis=0)
    mobile_centered = mobile - mobile.mean(axis=0)
    u, _, vt = np.linalg.svd(mobile_centered.T @ reference_centered)
    correction = np.sign(np.linalg.det(u @ vt))
    rotation = u @ np.diag([1.0, 1.0, correction]) @ vt
    aligned = mobile_centered @ rotation
    return float(np.sqrt(np.mean(np.sum((aligned - reference_centered) ** 2, axis=1))))


def evaluate_case(
    target: str, ideal_sdf: Path, native_pdb: Path, docked_sdf: Path
) -> dict[str, str]:
    ideal = Chem.RemoveHs(
        Chem.MolFromMolFile(str(ideal_sdf), removeHs=False, sanitize=True)
    )
    native = Chem.MolFromPDBFile(str(native_pdb), removeHs=True, sanitize=False)
    docked = Chem.MolFromMolFile(str(docked_sdf), removeHs=True, sanitize=True)
    if docked is None:
        # Older OpenBabel exports may need bond-order restoration.
        supplier = Chem.SDMolSupplier(str(docked_sdf), removeHs=False, sanitize=False)
        docked_raw = next(iter(supplier))
        docked = AllChem.AssignBondOrdersFromTemplate(
            ideal, Chem.RemoveHs(docked_raw, sanitize=False)
        )
    if docked is None:
        raise RuntimeError(f"Could not parse docked ligand for {target}")

    ideal_xyz = np.asarray(ideal.GetConformer().GetPositions(), dtype=float)
    native_xyz = np.asarray(native.GetConformer().GetPositions(), dtype=float)
    docked_xyz = np.asarray(docked.GetConformer().GetPositions(), dtype=float)

    if native_xyz.shape != ideal_xyz.shape:
        raise RuntimeError(f"Native and ideal heavy-atom counts do not match for {target}")

    native_template_rmsd = kabsch_rmsd(native_xyz, ideal_xyz)
    matches = docked.GetSubstructMatches(ideal, uniquify=False, useChirality=False)
    if not matches:
        raise RuntimeError("No graph match between the ideal and docked ligand")

    rmsds = [kabsch_rmsd(native_xyz, docked_xyz[np.asarray(match)]) for match in matches]
    minimum_rmsd = min(rmsds)

    RESULTS.mkdir(parents=True, exist_ok=True)
    return {
        "target": target,
        "pose": "Vina mode 1",
        "native_ligand": ideal.GetProp("_Name") if ideal.HasProp("_Name") else "",
        "heavy_atoms": str(ideal.GetNumAtoms()),
        "template_alignment_rmsd_A": f"{native_template_rmsd:.4f}",
        "redocking_rmsd_A": f"{minimum_rmsd:.4f}",
        "pass_threshold_A": "2.0",
        "status": "PASS" if minimum_rmsd < 2.0 else "FAIL",
    }


def main() -> None:
    cases = [
        (
            "5TC4; no NAD",
            WORK / "ligands" / "L34_ideal.sdf",
            WORK / "L34_native.pdb",
            WORK / "ligands" / "L34_redocked.sdf",
        ),
        (
            "7EHJ; NAD included",
            WORK / "J49_ideal.sdf",
            WORK / "7EHJ_J49_native_A.pdb",
            WORK / "ligands" / "J49_redocked.sdf",
        ),
    ]
    rows = [evaluate_case(*case) for case in cases]

    RESULTS.mkdir(parents=True, exist_ok=True)
    with (RESULTS / "MTHFD2_docking_validation.csv").open(
        "w", newline="", encoding="utf-8"
    ) as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "target",
                "pose",
                "native_ligand",
                "heavy_atoms",
                "template_alignment_rmsd_A",
                "redocking_rmsd_A",
                "pass_threshold_A",
                "status",
            ]
        )
        for row in rows:
            writer.writerow([row[key] for key in [
                "target",
                "pose",
                "native_ligand",
                "heavy_atoms",
                "template_alignment_rmsd_A",
                "redocking_rmsd_A",
                "pass_threshold_A",
                "status",
            ]])

    for row in rows:
        print(
            f"{row['target']}: redocking RMSD={row['redocking_rmsd_A']} A; "
            f"status={row['status']}"
        )


if __name__ == "__main__":
    main()
