from pathlib import Path

from openpyxl import load_workbook


ROOT = Path(__file__).resolve().parents[1]
PATH = ROOT / "data" / "genes" / "CellAgeManuscriptSupplementaryTables.xlsx"


workbook = load_workbook(PATH, read_only=True, data_only=True)
for sheet_name in workbook.sheetnames:
    sheet = workbook[sheet_name]
    preview = []
    for row in sheet.iter_rows(min_row=1, max_row=2, values_only=True):
        preview.append(" | ".join("" if value is None else str(value) for value in row[:8]))
    print(
        f"{sheet_name}\trows={sheet.max_row}\tcols={sheet.max_column}\t"
        + " || ".join(preview)
    )
