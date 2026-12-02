import gzip
import io
import re
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
GEO = ROOT / "data" / "geo"
META = ROOT / "data" / "metadata"
RESULTS = ROOT / "results"
RESULTS.mkdir(parents=True, exist_ok=True)


def clean_quoted(values: list[str]) -> list[str]:
    return [value.strip().strip('"') for value in values]


def series_matrix_samples(path: Path) -> pd.DataFrame:
    title = accession = None
    characteristics = []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("!series_matrix_table_begin"):
                break
            fields = line.rstrip("\n").split("\t")
            if line.startswith("!Sample_title"):
                title = clean_quoted(fields[1:])
            elif line.startswith("!Sample_geo_accession"):
                accession = clean_quoted(fields[1:])
            elif line.startswith("!Sample_characteristics_ch1"):
                characteristics.append(clean_quoted(fields[1:]))
    if title is None or accession is None:
        raise ValueError(f"{path.name} 缺少样本标题或 GSM 编号")
    samples = pd.DataFrame({"gsm": accession, "sample_title": title})
    for values in characteristics:
        keys = {value.split(":", 1)[0].strip().lower() for value in values}
        if len(keys) != 1:
            continue
        key = next(iter(keys)).replace(" ", "_")
        samples[key] = [value.split(":", 1)[1].strip() for value in values]
    return samples


def read_series_matrix(path: Path) -> pd.DataFrame:
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        lines = [
            line
            for line in handle
            if not line.startswith("!") and line.strip()
        ]
    frame = pd.read_csv(io.StringIO("".join(lines)), sep="\t")
    frame.columns = [column.strip('"') for column in frame.columns]
    return frame


def grade_group(value: str) -> str:
    normalized = value.upper().replace("GRADE", "").strip()
    if normalized in {"I", "I-II", "II"}:
        return "Low(I-II)"
    if normalized in {"III", "IV", "V"}:
        return "High(III-V)"
    raise ValueError(f"无法识别的 Thompson 分级：{value}")


def collapse_duplicate_genes(frame: pd.DataFrame, method: str = "median") -> pd.DataFrame:
    grouped = frame.groupby(level=0)
    return getattr(grouped, method)().sort_index()


# GSE70362: 48 tissue samples; retain the 24 nucleus pulposus samples.
gse70362 = read_series_matrix(GEO / "GSE70362_series_matrix.txt.gz")
samples_70362 = series_matrix_samples(GEO / "GSE70362_series_matrix.txt.gz")
samples_70362 = samples_70362.loc[
    samples_70362["tissue"].str.contains("Nucleus pulposus", case=False, na=False)
].copy()
samples_70362["grade"] = samples_70362["thompson_grade"].str.replace(
    "thompson grade:", "", regex=False
).str.strip()
samples_70362["group"] = samples_70362["grade"].map(grade_group)
samples_70362["dataset"] = "GSE70362-NP"
samples_70362["donor"] = samples_70362["individual"]

probe_entrez = gse70362["ID_REF"].astype(str).str.extract(r"^(-?\d+)_at$", expand=False)
gene_info = pd.read_csv(
    META / "Homo_sapiens.gene_info.gz",
    sep="\t",
    dtype={"GeneID": "Int64", "Symbol": "string"},
)
gene_info = gene_info.rename(columns={"#tax_id": "tax_id"})
gene_info = gene_info.loc[gene_info["tax_id"].eq(9606), ["GeneID", "Symbol"]]
gene_map = dict(zip(gene_info["GeneID"], gene_info["Symbol"]))

expr_70362 = gse70362.drop(columns="ID_REF").set_index(probe_entrez)
expr_70362.index.name = "entrez"
expr_70362 = expr_70362.loc[expr_70362.index.notna()].copy()
expr_70362.index = pd.to_numeric(expr_70362.index, errors="coerce")
expr_70362 = expr_70362.loc[expr_70362.index.notna()].copy()
expr_70362.index = expr_70362.index.astype(int).map(gene_map)
expr_70362 = expr_70362.loc[expr_70362.index.notna()]
expr_70362 = collapse_duplicate_genes(expr_70362.astype(float), "median")
expr_70362 = expr_70362.loc[:, samples_70362["gsm"]]
expr_70362.to_csv(RESULTS / "GSE70362_NP_expression_log2.csv.gz", compression="gzip")

# GSE186542: six independent NP RNA-seq samples with gene symbols.
gse186542 = pd.read_csv(
    GEO / "GSE186542_gene_expression.txt.gz",
    sep="\t",
    dtype={"gene_id": "string", "gene_name": "string"},
)
count_columns = [column for column in gse186542.columns if column.endswith("_count")]
counts = gse186542.loc[:, ["gene_name"] + count_columns].copy()
counts = counts.loc[counts["gene_name"].notna() & counts["gene_name"].ne("")]
counts = counts.groupby("gene_name", sort=True)[count_columns].sum()
counts = counts.loc[counts.sum(axis=1) > 0]
library_sizes = counts.sum(axis=0)
cpm = counts.div(library_sizes, axis=1) * 1_000_000
expr_186542 = np.log2(cpm + 1)
expr_186542.index.name = "gene"
expr_186542.to_csv(RESULTS / "GSE186542_expression_log2CPM.csv.gz", compression="gzip")

samples_186542 = pd.DataFrame(
    {
        "gsm": ["GSM5655437", "GSM5655438", "GSM5655439", "GSM5655440", "GSM5655441", "GSM5655442"],
        "sample_title": [
            "NP_control_1",
            "NP_control_2",
            "NP_control_3",
            "NP_degenerated_1",
            "NP_degenerated_2",
            "NP_degenerated_3",
        ],
        "count_column": [
            "NP_control_1_count",
            "NP_control_2_count",
            "NP_control_3_count",
            "NP_degenerated_1_count",
            "NP_degenerated_2_count",
            "NP_degenerated_3_count",
        ],
        "group": ["Low(I-III)", "Low(I-III)", "Low(I-III)", "High(IV-V)", "High(IV-V)", "High(IV-V)"],
        "dataset": "GSE186542",
        "donor": [
            "GSE186542_control_1",
            "GSE186542_control_2",
            "GSE186542_control_3",
            "GSE186542_degenerated_1",
            "GSE186542_degenerated_2",
            "GSE186542_degenerated_3",
        ],
    }
)
expr_186542 = expr_186542.loc[:, samples_186542["count_column"]]

sample_metadata = pd.concat(
    [
        samples_70362[["gsm", "sample_title", "donor", "grade", "group", "dataset"]],
        samples_186542[["gsm", "sample_title", "donor", "group", "dataset"]],
    ],
    ignore_index=True,
)
sample_metadata.to_csv(RESULTS / "bulk_sample_metadata.csv", index=False, encoding="utf-8-sig")

intersection = pd.read_csv(RESULTS / "mitocarta_hagr_overlap.csv")["gene"].astype(str)
sets = {
    "GSE70362_NP_MSR_subset.csv": expr_70362.reindex(intersection),
    "GSE186542_MSR_subset.csv": expr_186542.reindex(intersection),
}
coverage_rows = []
for filename, matrix in sets.items():
    matrix.to_csv(RESULTS / filename, encoding="utf-8-sig")
    coverage_rows.append(
        {
            "dataset": filename.split("_MSR")[0],
            "msr_genes_requested": len(intersection),
            "msr_genes_measured": int(matrix.notna().any(axis=1).sum()),
            "samples": matrix.shape[1],
        }
    )
pd.DataFrame(coverage_rows).to_csv(
    RESULTS / "msr_gene_coverage.csv", index=False, encoding="utf-8-sig"
)

print(pd.DataFrame(coverage_rows).to_string(index=False))
print("\nGSE70362 分组：")
print(samples_70362.groupby(["group", "grade"], dropna=False).size().to_string())
print(f"\nGSE70362 全部基因数：{expr_70362.shape[0]}")
print(f"GSE186542 全部基因数：{expr_186542.shape[0]}")
