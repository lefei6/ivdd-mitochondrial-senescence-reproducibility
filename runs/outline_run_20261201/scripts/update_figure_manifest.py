#!/usr/bin/env python3
"""Regenerate the figure manifest from the current PNG assets."""

from __future__ import annotations

import csv
import hashlib
from pathlib import Path

from PIL import Image


ROOT = Path(__file__).absolute().parents[1]
PNG_DIR = ROOT / "figures" / "png"
OUTPUT = ROOT / "figures" / "figure_manifest.csv"


def main() -> None:
    files = sorted(PNG_DIR.glob("*.png"))
    with OUTPUT.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["file", "width", "height", "bytes", "sha256"])
        for path in files:
            if path.name.endswith("_out.png") or path.name.endswith("_contact.png"):
                continue
            width, height = Image.open(path).size
            writer.writerow(
                [
                    path.name,
                    width,
                    height,
                    path.stat().st_size,
                    hashlib.sha256(path.read_bytes()).hexdigest(),
                ]
            )
    print(f"Wrote {OUTPUT}")


if __name__ == "__main__":
    main()
