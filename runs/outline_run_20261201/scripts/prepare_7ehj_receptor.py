#!/usr/bin/env python3
"""Extract the cofactor-complete MTHFD2 chain and native ligand from 7EHJ."""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np


ROOT = Path(__file__).absolute().parents[1]
WORK = ROOT / "work"
PDB_IN = WORK / "7EHJ.pdb"


def main() -> None:
    kept_lines = []
    native_xyz = []
    native_lines = []
    nad_lines = []
    protein_lines = []
    for line in PDB_IN.read_text(encoding="utf-8").splitlines():
        if not (line.startswith("ATOM") or line.startswith("HETATM")):
            continue
        chain_id = line[21]
        residue_name = line[17:20].strip()
        if chain_id != "A":
            continue
        if line.startswith("ATOM") or residue_name == "NAD":
            kept_lines.append(line)
            if line.startswith("ATOM"):
                protein_lines.append(line)
            if residue_name == "NAD":
                nad_lines.append(line)
        elif residue_name == "J49":
            native_lines.append(line)
            native_xyz.append(
                [float(line[30:38]), float(line[38:46]), float(line[46:54])]
            )

    if len(native_xyz) == 0:
        raise RuntimeError("J49 was not found in chain A")

    (WORK / "7EHJ_chainA_NAD.pdb").write_text(
        "\n".join(kept_lines + ["TER", "END", ""]),
        encoding="utf-8",
    )
    (WORK / "7EHJ_J49_native_A.pdb").write_text(
        "\n".join(native_lines + ["END", ""]),
        encoding="utf-8",
    )
    (WORK / "7EHJ_NAD_A.pdb").write_text(
        "\n".join(nad_lines + ["END", ""]),
        encoding="utf-8",
    )
    (WORK / "7EHJ_chainA_protein.pdb").write_text(
        "\n".join(protein_lines + ["TER", "END", ""]),
        encoding="utf-8",
    )

    native_xyz_array = np.asarray(native_xyz, dtype=float)
    center = native_xyz_array.mean(axis=0)
    extent = native_xyz_array.max(axis=0) - native_xyz_array.min(axis=0)
    box_size = np.maximum(extent + 10.0, np.repeat(24.0, 3))

    with (WORK / "7EHJ_receptor.box.txt").open("w", encoding="utf-8") as handle:
        handle.write(f"center_x = {center[0]:.3f}\n")
        handle.write(f"center_y = {center[1]:.3f}\n")
        handle.write(f"center_z = {center[2]:.3f}\n")
        handle.write(f"size_x = {box_size[0]:.3f}\n")
        handle.write(f"size_y = {box_size[1]:.3f}\n")
        handle.write(f"size_z = {box_size[2]:.3f}\n")

    with (WORK / "7EHJ_native_box_summary.csv").open(
        "w", newline="", encoding="utf-8"
    ) as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "target",
                "chain",
                "cofactor",
                "native_ligand",
                "center_x",
                "center_y",
                "center_z",
                "size_x",
                "size_y",
                "size_z",
            ]
        )
        writer.writerow(
            [
                "7EHJ",
                "A",
                "NAD",
                "J49",
                f"{center[0]:.3f}",
                f"{center[1]:.3f}",
                f"{center[2]:.3f}",
                f"{box_size[0]:.3f}",
                f"{box_size[1]:.3f}",
                f"{box_size[2]:.3f}",
            ]
        )

    print(
        "7EHJ prepared: chain A + NAD, J49 removed; "
        f"box center={center.round(3).tolist()}, "
        f"box size={box_size.round(3).tolist()}"
    )


if __name__ == "__main__":
    main()
