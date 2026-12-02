import gzip
import io
import json
import re
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
RESULTS = ROOT / "results"

series_path = DATA / "geo" / "GSE56081_series_matrix.txt.gz"
platform_path = DATA / "geo" / "platform" / "GPL15314_family.soft.gz"
gene_info_path = DATA / "metadata" / "Homo_sapiens.gene_info.gz"


def read_series(path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    titles = accessions = conditions = None
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        table_lines = []
        in_table = False
        for line in handle:
            if line.startswith("!Sample_title"):
                titles = [value.strip('"') for value in line.rstrip().split("\t")[1:]]
            elif line.startswith("!Sample_geo_accession"):
                accessions = [value.strip('"') for value in line.rstrip().split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                values = [value.strip('"') for value in line.rstrip().split("\t")[1:]]
                if all(value.startswith("condition:") for value in values):
                    conditions = [value.split(":", 1)[1].strip() for value in values]
            elif line.startswith("!series_matrix_table_begin"):
                in_table = True
            elif line.startswith("!series_matrix_table_end"):
                break
            elif in_table and line.strip():
                table_lines.append(line)
    if not all([titles, accessions, conditions]):
        raise ValueError("GSE56081 样本注释不完整")
    samples = pd.DataFrame(
        {
            "gsm": accessions,
            "sample_title": titles,
            "group": [
                "High(III-V)" if condition.lower().startswith("degener") else "Low(I)"
                for condition in conditions
            ],
            "condition": conditions,
            "dataset": "GSE56081",
        }
    )
    expression = pd.read_csv(io.StringIO("".join(table_lines)), sep="\t")
    expression.columns = [column.strip('"') for column in expression.columns]
    return samples, expression


def read_platform(path: Path) -> pd.DataFrame:
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        table_lines = []
        in_table = False
        for line in handle:
            if line.startswith("!platform_table_begin"):
                in_table = True
            elif line.startswith("!platform_table_end"):
                break
            elif in_table:
                table_lines.append(line)
    platform = pd.read_csv(io.StringIO("".join(table_lines)), sep="\t", dtype=str)
    return platform


samples, expression = read_series(series_path)
platform = read_platform(platform_path)

gene_info = pd.read_csv(
    gene_info_path,
    sep="\t",
    dtype={"Symbol": "string", "dbXrefs": "string"},
).rename(columns={"#tax_id": "tax_id"})
gene_info = gene_info.loc[gene_info["tax_id"].eq(9606), ["Symbol", "dbXrefs"]]

ensembl_to_symbol: dict[str, str] = {}
for symbol, xrefs in gene_info.itertuples(index=False):
    if pd.isna(symbol) or pd.isna(xrefs):
        continue
    for xref in str(xrefs).split("|"):
        if xref.startswith("Ensembl:"):
            ensembl_id = xref.split(":", 1)[1].split(".")[0]
            ensembl_to_symbol[ensembl_id] = str(symbol).upper()

probe_to_symbol = {}
for probe, ensembl_ids in platform.loc[:, ["ID", "ENSEMBL_ID"]].itertuples(index=False):
    if pd.isna(ensembl_ids):
        continue
    for ensembl_id in str(ensembl_ids).replace(",", "///").split("///"):
        ensembl_id = ensembl_id.strip().split(".")[0]
        symbol = ensembl_to_symbol.get(ensembl_id)
        if symbol:
            probe_to_symbol[probe] = symbol
            break

accession_pattern = re.compile(r"(?:NM_|NR_|XM_|XR_)\d+|ENST\d+")
mapping_path = RESULTS / "GPL15314_probe_to_symbol.csv"
accessions = set()
for value in platform["ACCESSION_STRING"].dropna():
    accessions.update(accession_pattern.findall(str(value)))

accession_to_symbol = {}
ordered_accessions = sorted(accessions)
print(f"待查询登录号：{len(ordered_accessions)}")
for start in range(0, len(ordered_accessions), 300):
    terms = ",".join(ordered_accessions[start : start + 300])
    payload = urllib.parse.urlencode(
        {
            "q": terms,
            "scopes": "refseq,rna,ensembl.transcript",
            "fields": "symbol",
            "species": "human",
        }
    ).encode()
    request = urllib.request.Request(
        "https://mygene.info/v3/query",
        data=payload,
        headers={"Content-Type": "application/x-www-form-urlencoded"},
    )
    with urllib.request.urlopen(request, timeout=90) as response:
        records = json.loads(response.read().decode())
    for record in records:
        query = record.get("query")
        symbol = record.get("symbol")
        if query and symbol:
            accession_to_symbol[query] = str(symbol).upper()

sequence_to_symbol = {}
for probe, accession_string, sequence in platform.loc[
    :, ["ID", "ACCESSION_STRING", "SEQUENCE"]
].itertuples(index=False):
    if probe in probe_to_symbol:
        if pd.notna(sequence):
            sequence_to_symbol[str(sequence).upper()] = probe_to_symbol[probe]
        continue
    if pd.isna(accession_string):
        continue
    for accession in accession_pattern.findall(str(accession_string)):
        symbol = accession_to_symbol.get(accession)
        if symbol:
            probe_to_symbol[probe] = symbol
            if pd.notna(sequence):
                sequence_to_symbol[str(sequence).upper()] = symbol
            break

print(f"注释平台行映射基因：{len(probe_to_symbol)}")
print(f"可转移注释的唯一序列：{len(sequence_to_symbol)}")
pd.DataFrame(
    [{"probe": probe, "gene": gene} for probe, gene in probe_to_symbol.items()]
).to_csv(mapping_path, index=False, encoding="utf-8-sig")

print(f"平台探针数：{len(platform)}；有基因符号映射：{len(probe_to_symbol)}")
print(
    "平台 ENSEMBL_ID 非空："
    f"{platform['ENSEMBL_ID'].notna().sum()}；ACCESSION_STRING 非空："
    f"{platform['ACCESSION_STRING'].notna().sum()}"
)

expression = expression.set_index(expression.columns[0])
expression.index.name = "probe"
expression.index = expression.index.astype(str).str.strip('"')
expression.columns = [column.strip('"') for column in expression.columns]
platform_sequence = dict(zip(platform["ID"].astype(str), platform["SEQUENCE"]))
for probe in expression.index:
    if probe in probe_to_symbol:
        continue
    sequence = platform_sequence.get(probe)
    if pd.notna(sequence):
        symbol = sequence_to_symbol.get(str(sequence).upper())
        if symbol:
            probe_to_symbol[probe] = symbol
print(f"表达探针数：{len(expression)}；与平台注释重叠：{expression.index.isin(probe_to_symbol).sum()}")
platform_ids = set(platform["ID"].astype(str).str.strip('"'))
print(f"探针 ID 交集：{len(set(expression.index).intersection(platform_ids))}")
print("表达探针示例：", list(expression.index[:3]))
print("平台探针示例：", list(platform["ID"].astype(str).str.strip('"')[:3]))
expression = expression.loc[expression.index.isin(probe_to_symbol)]
expression.index = expression.index.map(probe_to_symbol)
expression = expression.apply(pd.to_numeric, errors="coerce")
expression = expression.T.groupby(level=0).median().T
expression = expression.loc[:, samples["gsm"]]

expression.to_csv(
    RESULTS / "GSE56081_expression_log2.csv.gz",
    compression="gzip",
)
samples.to_csv(
    RESULTS / "GSE56081_sample_metadata.csv",
    index=False,
    encoding="utf-8-sig",
)

msr = pd.read_csv(RESULTS / "mitocarta_hagr_overlap.csv")["gene"].astype(str)
coverage = pd.DataFrame(
    [
        {
            "dataset": "GSE56081",
            "msr_genes_requested": len(msr),
            "msr_genes_measured": int(msr.isin(expression.index).sum()),
            "samples": expression.shape[1],
            "total_genes": expression.shape[0],
        }
    ]
)
coverage.to_csv(RESULTS / "GSE56081_msr_gene_coverage.csv", index=False, encoding="utf-8-sig")
print(coverage.to_string(index=False))
print(samples.groupby("group").size().to_string())
