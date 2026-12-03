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


def main() -> None:
    ideal = Chem.RemoveHs(
        Chem.MolFromMolFile(
            str(WORK / "ligands" / "L34_ideal.sdf"),
            removeHs=False,
            sanitize=True,
        )
    )
    native = Chem.MolFromPDBFile(
        str(WORK / "L34_native.pdb"), removeHs=True, sanitize=False
    )
    supplier = Chem.SDMolSupplier(
        str(WORK / "ligands" / "L34_redocked.sdf"),
        removeHs=False,
        sanitize=False,
    )
    docked_raw = next(iter(supplier))
    docked = AllChem.AssignBondOrdersFromTemplate(
        ideal, Chem.RemoveHs(docked_raw, sanitize=False)
    )
    if docked is None:
        raise RuntimeError("Could not restore bond orders in the redocked ligand")

    ideal_xyz = np.asarray(ideal.GetConformer().GetPositions(), dtype=float)
    native_xyz = np.asarray(native.GetConformer().GetPositions(), dtype=float)
    docked_xyz = np.asarray(docked.GetConformer().GetPositions(), dtype=float)

    if native_xyz.shape != ideal_xyz.shape:
        raise RuntimeError("Native and ideal heavy-atom counts do not match")

    native_template_rmsd = kabsch_rmsd(native_xyz, ideal_xyz)
    matches = docked.GetSubstructMatches(ideal, uniquify=False, useChirality=False)
    if not matches:
        raise RuntimeError("No graph match between the ideal and docked ligand")

    rmsds = [kabsch_rmsd(native_xyz, docked_xyz[np.asarray(match)]) for match in matches]
    minimum_rmsd = min(rmsds)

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
        writer.writerow(
            [
                "5TC4",
                "Vina mode 1",
                "L34",
                ideal.GetNumAtoms(),
                f"{native_template_rmsd:.4f}",
                f"{minimum_rmsd:.4f}",
                "2.0",
                "PASS" if minimum_rmsd < 2.0 else "FAIL",
            ]
        )

    print(
        f"Native template RMSD={native_template_rmsd:.4f} A; "
        f"redocking RMSD={minimum_rmsd:.4f} A; "
        f"status={'PASS' if minimum_rmsd < 2.0 else 'FAIL'}"
    )


if __name__ == "__main__":
    main()
