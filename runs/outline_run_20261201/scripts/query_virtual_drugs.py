from __future__ import annotations

import json
import time
import urllib.parse
import urllib.request
import uuid
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
ENRICHR = "https://maayanlab.cloud/Enrichr"


def request_json(url: str, data: bytes | None = None, timeout: int = 300) -> dict:
    last_error = None
    for attempt in range(3):
        try:
            request = urllib.request.Request(
                url,
                data=data,
                headers={
                    "Content-Type": "application/x-www-form-urlencoded"
                    if data is None
                    else "multipart/form-data; boundary=headless",
                },
            )
            with urllib.request.urlopen(request, timeout=timeout) as response:
                return json.loads(response.read().decode())
        except Exception as error:
            last_error = error
            time.sleep(2 ** (attempt + 1))
    raise last_error


def submit(genes: list[str], label: str) -> int:
    boundary = f"----CodexBoundary{uuid.uuid4().hex}"
    chunks = []
    for name, value in {"list": "\n".join(genes), "description": label}.items():
        chunks.append(
            (
                f"--{boundary}\r\n"
                f'Content-Disposition: form-data; name="{name}"\r\n\r\n'
                f"{value}\r\n"
            ).encode()
        )
    chunks.append(f"--{boundary}--\r\n".encode())
    request = urllib.request.Request(
        f"{ENRICHR}/addList",
        data=b"".join(chunks),
        headers={"Content-Type": f"multipart/form-data; boundary={boundary}"},
    )
    with urllib.request.urlopen(request, timeout=300) as response:
        result = json.loads(response.read().decode())
    return int(result["userListId"])


def fetch(user_list_id: int, library: str) -> pd.DataFrame:
    query = urllib.parse.urlencode({"userListId": user_list_id, "backgroundType": library})
    result = request_json(f"{ENRICHR}/enrich?{query}")
    frame = pd.DataFrame(
        result.get(library, []),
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
    frame["library"] = library
    return frame.sort_values("adjusted_p")


signature = pd.read_csv(RESULTS / "virtual_SOD2_association_signature.csv")
positive = signature.loc[signature["pooled_spearman_rho"] > 0].head(150)["gene"].tolist()
negative = signature.loc[signature["pooled_spearman_rho"] < 0].head(150)["gene"].tolist()

positive_id = submit(positive, "Virtual SOD2 knockdown down-regulated program")
negative_id = submit(negative, "Virtual SOD2 knockdown up-regulated program")

hits = []
for library in ["Drug_Perturbations_from_GEO_up", "Drug_Perturbations_from_GEO_down"]:
    hits.append(fetch(positive_id, library))
    hits.append(fetch(negative_id, library))
combined = pd.concat(hits, ignore_index=True)
combined = combined.sort_values(["adjusted_p", "p_value"]).head(500)
combined.to_csv(
    RESULTS / "virtual_drug_repurposing_L1000.csv",
    index=False,
    encoding="utf-8-sig",
)
print(combined.head(20).to_string(index=False))
