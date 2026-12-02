from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import ttest_ind


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"


def analyse(expression: pd.DataFrame, group: pd.Series, dataset: str) -> pd.DataFrame:
    high = group.index[group.astype(str).str.startswith("High")].tolist()
    low = group.index[group.astype(str).str.startswith("Low")].tolist()
    high = [sample for sample in high if sample in expression.columns]
    low = [sample for sample in low if sample in expression.columns]
    high_values = expression.loc[:, high].to_numpy(dtype=float)
    low_values = expression.loc[:, low].to_numpy(dtype=float)
    statistic, p_value = ttest_ind(
        high_values,
        low_values,
        axis=1,
        equal_var=False,
        nan_policy="omit",
    )
    frame = pd.DataFrame(
        {
            "gene": expression.index,
            "n_high": len(high),
            "n_low": len(low),
            "mean_high": high_values.mean(axis=1),
            "mean_low": low_values.mean(axis=1),
            "log2FC": high_values.mean(axis=1) - low_values.mean(axis=1),
            "t": statistic,
            "p": p_value,
        }
    ).set_index("gene")
    ordered = frame["p"].sort_values()
    m = len(ordered)
    ranks = np.arange(m, 0, -1)
    adjusted = np.minimum.accumulate((ordered.to_numpy() * m / ranks)[::-1])[::-1]
    frame.loc[ordered.index, "adj.P"] = adjusted
    frame["dataset"] = dataset
    return frame.sort_values(["adj.P", "p"]).reset_index()


metadata = pd.read_csv(RESULTS / "bulk_sample_metadata.csv")

gse70362 = pd.read_csv(RESULTS / "GSE70362_NP_expression_log2.csv.gz", index_col=0)
meta_70362 = metadata.loc[metadata["dataset"].eq("GSE70362-NP")].set_index("gsm")
de_70362 = analyse(gse70362, meta_70362["group"], "GSE70362-NP")
de_70362.to_csv(RESULTS / "GSE70362_NP_all_DEGs.csv", index=False, encoding="utf-8-sig")

gse186542 = pd.read_csv(RESULTS / "GSE186542_expression_log2CPM.csv.gz", index_col=0)
meta_186542 = metadata.loc[metadata["dataset"].eq("GSE186542")].copy()
meta_186542["count_column"] = [
    "NP_control_1_count",
    "NP_control_2_count",
    "NP_control_3_count",
    "NP_degenerated_1_count",
    "NP_degenerated_2_count",
    "NP_degenerated_3_count",
]
meta_186542 = meta_186542.set_index("count_column")
de_186542 = analyse(gse186542, meta_186542["group"], "GSE186542")
de_186542.to_csv(RESULTS / "GSE186542_all_DEGs.csv", index=False, encoding="utf-8-sig")

msr = pd.read_csv(RESULTS / "mitocarta_hagr_overlap.csv")["gene"].astype(str)
discovery_msr = de_70362.loc[de_70362["gene"].isin(msr)].copy()
validation_msr = de_186542.loc[de_186542["gene"].isin(msr)].copy()
discovery_msr["DEG_0.5_0.05"] = (
    discovery_msr["log2FC"].abs().gt(0.5) & discovery_msr["adj.P"].lt(0.05)
)
validation_msr["DEG_0.5_0.05"] = (
    validation_msr["log2FC"].abs().gt(0.5) & validation_msr["adj.P"].lt(0.05)
)
discovery_msr.to_csv(RESULTS / "MSR_genes_discovery_stats.csv", index=False, encoding="utf-8-sig")
validation_msr.to_csv(RESULTS / "MSR_genes_validation_stats.csv", index=False, encoding="utf-8-sig")

print(f"GSE70362 检测基因数：{len(de_70362)}")
print(f"GSE70362 DEGs：{int((de_70362['log2FC'].abs().gt(0.5) & de_70362['adj.P'].lt(0.05)).sum())}")
print(
    "GSE70362 MSR-DEGs："
    f"{int(discovery_msr['DEG_0.5_0.05'].sum())} / {len(discovery_msr)}"
)
print(f"GSE186542 MSR-DEGs：{int(validation_msr['DEG_0.5_0.05'].sum())} / {len(validation_msr)}")
print("\n发现集最显著 MSR 基因：")
print(
    discovery_msr.sort_values("adj.P")
    .loc[:, ["gene", "log2FC", "p", "adj.P", "DEG_0.5_0.05"]]
    .head(15)
    .to_string(index=False)
)
