from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
SUPP = ROOT / "data" / "geo" / "PMC4201740_supplementary"
RESULTS = ROOT / "results"

targets = set(pd.read_csv(RESULTS / "mitocarta_hagr_overlap.csv")["gene"].astype(str))
for path in sorted(SUPP.glob("*.xlsx")):
    workbook = pd.ExcelFile(path, engine="openpyxl")
    for sheet in workbook.sheet_names:
        frame = pd.read_excel(path, sheet_name=sheet, header=None, dtype=str)
        matches = frame.apply(
            lambda column: column.astype(str).str.upper().isin(targets)
        ).any(axis=1)
        print(f"{path.name}\t{sheet}\tshape={frame.shape}\ttarget_rows={int(matches.sum())}")
        if matches.any():
            print(frame.loc[matches].head(20).to_string(index=False, header=False))
