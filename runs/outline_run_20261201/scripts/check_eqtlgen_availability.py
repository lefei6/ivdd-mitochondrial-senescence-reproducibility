import tarfile
import json
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
DATA = ROOT / "data"

selected = pd.read_csv(RESULTS / "ML_grouped_nested_performance.csv")
genes = selected.loc[0, "final_features"].split(",")

gene_info = pd.read_csv(
    DATA / "metadata" / "Homo_sapiens.gene_info.gz",
    sep="\t",
    dtype={"Symbol": "string", "dbXrefs": "string"},
).rename(columns={"#tax_id": "tax_id"})
gene_info = gene_info.loc[gene_info["tax_id"].eq(9606)]

symbol_to_ensembl = {}
for symbol, xrefs in gene_info.loc[:, ["Symbol", "dbXrefs"]].itertuples(index=False):
    if pd.isna(symbol):
        continue
    for xref in str(xrefs).split("|"):
        if xref.startswith("Ensembl:"):
            symbol_to_ensembl[str(symbol).upper()] = xref.split(":", 1)[1].split(".")[0]
            break

archive_path = DATA / "external" / "eqtlgen" / "eQTLGen.eQTL.tar.gz"
with tarfile.open(archive_path, "r:gz") as archive:
    archive_names = set(archive.getnames())

rows = []
for gene in genes:
    grch37_ensembl = None
    lookup_url = (
        "https://grch37.rest.ensembl.org/lookup/symbol/homo_sapiens/"
        + urllib.parse.quote(gene)
    )
    try:
        request = urllib.request.Request(lookup_url, headers={"Accept": "application/json"})
        with urllib.request.urlopen(request, timeout=30) as response:
            grch37_ensembl = json.loads(response.read().decode()).get("id")
    except Exception:
        pass
    ensembl = grch37_ensembl or symbol_to_ensembl.get(gene)
    expected = f"eQTLGen.eQTL/{ensembl}.RDat" if ensembl else None
    rows.append(
        {
            "gene": gene,
            "ensembl_id": ensembl,
            "assembly": "GRCh37" if grch37_ensembl else "current",
            "eqtlgen_twas_file_present": bool(expected and expected in archive_names),
            "file": expected,
        }
    )

availability = pd.DataFrame(rows)
availability.to_csv(
    RESULTS / "eqtlgen_candidate_availability.csv",
    index=False,
    encoding="utf-8-sig",
)
print(availability.to_string(index=False))
