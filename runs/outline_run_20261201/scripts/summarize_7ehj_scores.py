#!/usr/bin/env python3
"""Collect mode-1 Vina scores from the 7EHJ docking logs."""

from __future__ import annotations

import csv
import re
from pathlib import Path


ROOT = Path(__file__).absolute().parents[1]
WORK = ROOT / "work" / "ligands"
RESULTS = ROOT / "results"

ligands = [
    ("J49", "J49", "validated reference"),
    ("Quercetin", "quercetin", "post-validation candidate"),
    ("Curcumin", "curcumin", "post-validation candidate"),
    ("Resveratrol", "resveratrol", "post-validation candidate"),
    ("Metformin", "metformin", "post-validation candidate"),
]


def main() -> None:
    rows = []
    for label, stem, status in ligands:
        log = WORK / f"{stem}_7EHJ_vina.log"
        if not log.exists() and stem == "J49":
            log = WORK / "J49_redock_vina.log"
        text = log.read_text(encoding="utf-8", errors="replace")
        match = re.search(r"^\s+1\s+(-?\d+\.\d+)\s+", text, re.MULTILINE)
        if not match:
            raise RuntimeError(f"Mode 1 score not found in {log}")
        rows.append(
            [
                "7EHJ",
                "mode 1",
                label,
                "chain A; NAD included",
                match.group(1),
                status,
            ]
        )

    with (RESULTS / "MTHFD2_docking_7EHJ_scores.csv").open(
        "w", newline="", encoding="utf-8"
    ) as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "target",
                "pose",
                "native_ligand",
                "receptor_preparation",
                "vina_score_kcal_mol",
                "status",
            ]
        )
        writer.writerows(rows)
    print(f"Wrote {len(rows)} 7EHJ docking scores.")


if __name__ == "__main__":
    main()
