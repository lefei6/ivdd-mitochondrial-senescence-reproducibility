from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "genes"
RESULTS = ROOT / "results"
RESULTS.mkdir(parents=True, exist_ok=True)

mito_path = DATA / "Human.MitoCarta3.0.xls"
cellage_path = RESULTS / "cellage_genes.csv"

mito = pd.read_excel(
    mito_path,
    sheet_name="A Human MitoCarta3.0",
    dtype={"Symbol": "string"},
)
mito = mito.loc[mito["MitoCarta3.0_List"].eq("MitoCarta3.0")].copy()
mito_symbols = (
    mito["Symbol"]
    .dropna()
    .astype(str)
    .str.strip()
    .str.upper()
    .drop_duplicates()
    .sort_values()
)

cellage = pd.read_csv(cellage_path, usecols=["gene"])
cellage_symbols = (
    cellage["gene"]
    .dropna()
    .astype(str)
    .str.strip()
    .str.upper()
    .drop_duplicates()
    .sort_values()
)

mito_out = pd.DataFrame({"gene": mito_symbols})
cellage_out = pd.DataFrame({"gene": cellage_symbols})
overlap = sorted(set(mito_symbols).intersection(cellage_symbols))

genage = pd.read_csv(RESULTS / "genage_genes.csv", usecols=["gene"])
genage_symbols = (
    genage["gene"]
    .dropna()
    .astype(str)
    .str.strip()
    .str.upper()
    .drop_duplicates()
    .sort_values()
)
hagr_symbols = pd.Index(cellage_symbols).union(pd.Index(genage_symbols)).sort_values()
extended_overlap = sorted(set(mito_symbols).intersection(hagr_symbols))

mito_out.to_csv(DATA / "mitocarta3_human_symbols.csv", index=False, encoding="utf-8-sig")
cellage_out.to_csv(DATA / "cellage_human_symbols.csv", index=False, encoding="utf-8-sig")
pd.DataFrame({"gene": overlap}).to_csv(
    RESULTS / "mitocarta_cellage_overlap.csv",
    index=False,
    encoding="utf-8-sig",
)
pd.DataFrame({"gene": hagr_symbols}).to_csv(
    DATA / "hagr_union_human_symbols.csv",
    index=False,
    encoding="utf-8-sig",
)
pd.DataFrame({"gene": extended_overlap}).to_csv(
    RESULTS / "mitocarta_hagr_overlap.csv",
    index=False,
    encoding="utf-8-sig",
)

summary = pd.DataFrame(
    [
        {"gene_set": "MitoCarta3.0 human", "n_genes": len(mito_symbols)},
        {"gene_set": "CellAge current BigBed", "n_genes": len(cellage_symbols)},
        {"gene_set": "MitoCarta3.0 ∩ CellAge", "n_genes": len(overlap)},
        {"gene_set": "CellAge ∪ GenAge (HAGR)", "n_genes": len(hagr_symbols)},
        {"gene_set": "MitoCarta3.0 ∩ HAGR", "n_genes": len(extended_overlap)},
    ]
)
summary.to_csv(RESULTS / "gene_set_summary.csv", index=False, encoding="utf-8-sig")
print(summary.to_string(index=False))
print("交集基因：")
print(", ".join(overlap))
print(f"\n扩展 HAGR 交集：{len(extended_overlap)} 个基因")
print(", ".join(extended_overlap))
