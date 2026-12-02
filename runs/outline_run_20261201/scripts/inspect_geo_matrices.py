import gzip
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GEO = ROOT / "data" / "geo"


def inspect(path: Path) -> None:
    print(f"\n===== {path.name} =====")
    header_lines = []
    matrix_header = None
    first_rows = []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        in_table = False
        for line in handle:
            line = line.rstrip("\n")
            if not in_table:
                if line.startswith("!Series_platform_id") or line.startswith(
                    ("!Sample_title", "!Sample_geo_accession", "!Sample_characteristics_ch1")
                ):
                    header_lines.append(line)
                if line == "!series_matrix_table_begin":
                    in_table = True
            else:
                if line == "!series_matrix_table_end":
                    break
                if matrix_header is None:
                    matrix_header = line.split("\t")
                elif len(first_rows) < 3:
                    first_rows.append(line.split("\t"))

    for line in header_lines:
        print(line)
    print(f"matrix_columns={len(matrix_header or [])}")
    print(f"matrix_header={matrix_header[:8] if matrix_header else None}")
    for row in first_rows:
        print(row[:8])


for matrix in [
    GEO / "GSE56081_series_matrix.txt.gz",
    GEO / "GSE70362_series_matrix.txt.gz",
    GEO / "GSE186542_series_matrix.txt.gz",
]:
    inspect(matrix)
