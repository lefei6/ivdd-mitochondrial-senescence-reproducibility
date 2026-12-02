import json
import time
import urllib.parse
import urllib.request
import uuid
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
BASE = "https://maayanlab.cloud/Enrichr"
LIBRARIES = [
    "GO_Biological_Process_2025",
    "KEGG_2021_Human",
    "Reactome_2022",
]


def request_json(url: str, data: bytes | None = None) -> dict | list:
    request = urllib.request.Request(
        url,
        data=data,
        headers={"Content-Type": "application/x-www-form-urlencoded"},
    )
    with urllib.request.urlopen(request, timeout=120) as response:
        return json.loads(response.read().decode())


def submit_genes(genes: list[str], label: str) -> int:
    boundary = f"----CodexBoundary{uuid.uuid4().hex}"
    fields = {"list": "\n".join(genes), "description": label}
    chunks = []
    for name, value in fields.items():
        chunks.append(
            (
                f"--{boundary}\r\n"
                f'Content-Disposition: form-data; name="{name}"\r\n\r\n'
                f"{value}\r\n"
            ).encode()
        )
    chunks.append(f"--{boundary}--\r\n".encode())
    payload = b"".join(chunks)
    request = urllib.request.Request(
        f"{BASE}/addList",
        data=payload,
        headers={"Content-Type": f"multipart/form-data; boundary={boundary}"},
    )
    with urllib.request.urlopen(request, timeout=120) as http_response:
        response = json.loads(http_response.read().decode())
    if response.get("userListId") is None:
        raise RuntimeError(f"Enrichr 未返回 userListId：{response}")
    return int(response["userListId"])


def fetch_library(user_list_id: int, library: str) -> pd.DataFrame:
    query = urllib.parse.urlencode(
        {"userListId": user_list_id, "backgroundType": library}
    )
    response = request_json(f"{BASE}/enrich?{query}")
    records = response.get(library, [])
    frame = pd.DataFrame(
        records,
        columns=[
            "rank",
            "term",
            "p_value",
            "z_score",
            "combined_score",
            "genes",
            "adjusted_p",
            "old_p_value",
            "old_adjusted_p",
        ],
    )
    return frame.sort_values("adjusted_p")


de = pd.read_csv(RESULTS / "GSE70362_NP_all_DEGs.csv")
deg = de.loc[
    de["log2FC"].abs().gt(0.5) & de["adj.P"].lt(0.05)
].copy()
sets = {
    "all_DEGs": deg["gene"].astype(str).tolist(),
    "up_DEGs": deg.loc[deg["log2FC"].gt(0), "gene"].astype(str).tolist(),
    "down_DEGs": deg.loc[deg["log2FC"].lt(0), "gene"].astype(str).tolist(),
}

summary_rows = []
for label, genes in sets.items():
    if not genes:
        continue
    user_list_id = submit_genes(genes, f"GSE70362_NP_{label}")
    for library in LIBRARIES:
        frame = fetch_library(user_list_id, library)
        frame.insert(0, "gene_set", label)
        frame.insert(1, "n_input_genes", len(genes))
        frame.head(50).to_csv(
            RESULTS / f"enrichment_{label}_{library}.csv",
            index=False,
            encoding="utf-8-sig",
        )
        significant = frame.loc[frame["adjusted_p"].lt(0.05)]
        summary_rows.append(
            {
                "gene_set": label,
                "n_input_genes": len(genes),
                "library": library,
                "n_significant_terms": len(significant),
                "top_term": significant["term"].iloc[0] if len(significant) else None,
                "top_adjusted_p": (
                    significant["adjusted_p"].iloc[0] if len(significant) else None
                ),
            }
        )
        time.sleep(0.5)

summary = pd.DataFrame(summary_rows)
summary.to_csv(RESULTS / "enrichment_summary.csv", index=False, encoding="utf-8-sig")
print(summary.to_string(index=False))
