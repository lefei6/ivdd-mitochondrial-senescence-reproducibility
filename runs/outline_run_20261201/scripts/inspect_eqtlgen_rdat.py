import tarfile
from pathlib import Path

import pandas as pd
import pyreadr


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
DATA = ROOT / "data"

availability = pd.read_csv(RESULTS / "eqtlgen_candidate_availability.csv")
archive_path = DATA / "external" / "eqtlgen" / "eQTLGen.eQTL.tar.gz"
unpacked = DATA / "external" / "eqtlgen" / "unpacked"
unpacked.mkdir(parents=True, exist_ok=True)

rows = []
with tarfile.open(archive_path, "r:gz") as archive:
    names = set(archive.getnames())
    for record in availability.itertuples(index=False):
        if not bool(record.eqtlgen_twas_file_present):
            rows.append(
                {
                    "gene": record.gene,
                    "file_present": False,
                    "snps_in_model": 0,
                    "nonzero_top1_weights": 0,
                    "top_snp_p": None,
                    "hsq": None,
                    "hsq_p": None,
                    "n_samples": None,
                }
            )
            continue

        member = record.file
        target = unpacked / member
        if not target.exists():
            archive.extract(member, unpacked)
        data = pyreadr.read_r(target)
        snps = data["snps"]
        weights = data["wgt.matrix"]
        top_weights = weights["top1"] if "top1" in weights else pd.Series(dtype=float)
        signal = data["signal"]
        rows.append(
            {
                "gene": record.gene,
                "file_present": True,
                "snps_in_model": len(snps),
                "nonzero_top1_weights": int((top_weights.fillna(0) != 0).sum()),
                "top_snp_p": float(signal["TopSNP_Pvalue"].iloc[0]),
                "hsq": float(data["hsq"].iloc[0, 0]),
                "hsq_p": float(data["hsq.pv"].iloc[0, 0]),
                "n_samples": int(data["N.tot"].iloc[0, 0]),
            }
        )

frame = pd.DataFrame(rows)
frame.to_csv(
    RESULTS / "eqtlgen_rdat_summary.csv",
    index=False,
    encoding="utf-8-sig",
)
print(frame.to_string(index=False))
