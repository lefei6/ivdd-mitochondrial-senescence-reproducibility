from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, pearsonr, spearmanr


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
GRADE_MAP = {"I": 1.0, "I-II": 1.5, "II": 2.0, "III": 3.0, "IV": 4.0, "V": 5.0}

metadata = pd.read_csv(RESULTS / "bulk_sample_metadata.csv")
metadata = metadata.loc[metadata["dataset"].eq("GSE70362-NP")].copy()
metadata["grade_numeric"] = metadata["grade"].map(GRADE_MAP)
expression = pd.read_csv(
    RESULTS / "GSE70362_NP_expression_log2.csv.gz",
    index_col=0,
)
genes = pd.read_csv(RESULTS / "mitocarta_hagr_overlap.csv")["gene"].astype(str)
genes = genes.loc[genes.isin(expression.index)]

repeated_donor_mask = metadata["donor"].map(
    metadata.groupby("donor")["grade_numeric"].nunique()
).gt(1)
center_meta = metadata.loc[repeated_donor_mask].copy()

rows = []
for gene in genes:
    values = expression.loc[gene, metadata["gsm"]].astype(float)
    overall = spearmanr(values, metadata["grade_numeric"])

    centered_x = []
    centered_grade = []
    for donor, frame in center_meta.groupby("donor"):
        donor_values = values.loc[frame["gsm"]].astype(float)
        centered_x.extend((donor_values - donor_values.mean()).tolist())
        centered_grade.extend(
            (frame["grade_numeric"] - frame["grade_numeric"].mean()).tolist()
        )
    donor_test = pearsonr(centered_x, centered_grade)
    rows.append(
        {
            "gene": gene,
            "overall_spearman_rho": float(overall.statistic),
            "overall_p": float(overall.pvalue),
            "within_donor_pearson_r": float(donor_test.statistic),
            "within_donor_p": float(donor_test.pvalue),
            "repeated_samples": len(center_meta),
            "repeated_donors": center_meta["donor"].nunique(),
        }
    )

trends = pd.DataFrame(rows)
trends["overall_adjusted_p"] = false_discovery_control(
    trends["overall_p"].fillna(1).clip(0, 1).to_numpy(),
    method="bh",
)
trends["within_donor_adjusted_p"] = false_discovery_control(
    trends["within_donor_p"].fillna(1).clip(0, 1).to_numpy(),
    method="bh",
)
trends.sort_values("overall_p").to_csv(
    RESULTS / "bulk_grade_trends.csv",
    index=False,
    encoding="utf-8-sig",
)
print(trends.sort_values("overall_p").head(15).to_string(index=False))
