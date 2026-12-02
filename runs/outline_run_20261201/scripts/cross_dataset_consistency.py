from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest, spearmanr
from sklearn.metrics import roc_auc_score


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"

discovery_stats = pd.read_csv(RESULTS / "MSR_genes_discovery_stats.csv")
validation_stats = pd.read_csv(RESULTS / "MSR_genes_validation_stats.csv")
merged = discovery_stats.merge(
    validation_stats,
    on="gene",
    suffixes=("_discovery", "_validation"),
)
nonzero = merged.loc[
    merged["log2FC_discovery"].ne(0) & merged["log2FC_validation"].ne(0)
].copy()
nonzero["direction_concordant"] = (
    np.sign(nonzero["log2FC_discovery"]) == np.sign(nonzero["log2FC_validation"])
)
concordant = int(nonzero["direction_concordant"].sum())
discordant = len(nonzero) - concordant
correlation = spearmanr(
    nonzero["log2FC_discovery"],
    nonzero["log2FC_validation"],
)
sign_test = binomtest(concordant, len(nonzero), 0.5, alternative="two-sided")

selected = pd.read_csv(RESULTS / "ML_grouped_nested_performance.csv")
selected_genes = selected.loc[0, "final_features"].split(",")

metadata = pd.read_csv(RESULTS / "bulk_sample_metadata.csv")
discovery_expr = pd.read_csv(
    RESULTS / "GSE70362_NP_expression_log2.csv.gz",
    index_col=0,
)
validation_expr = pd.read_csv(
    RESULTS / "GSE186542_expression_log2CPM.csv.gz",
    index_col=0,
)
meta_discovery = metadata.loc[metadata["dataset"].eq("GSE70362-NP")].set_index("gsm")
meta_validation = metadata.loc[metadata["dataset"].eq("GSE186542")].copy()
meta_validation["count_column"] = [
    "NP_control_1_count",
    "NP_control_2_count",
    "NP_control_3_count",
    "NP_degenerated_1_count",
    "NP_degenerated_2_count",
    "NP_degenerated_3_count",
]
meta_validation = meta_validation.set_index("count_column")

y_discovery = meta_discovery["group"].str.startswith("High").astype(int).to_numpy()
y_validation = meta_validation["group"].str.startswith("High").astype(int).to_numpy()

rows = []
for gene in selected_genes:
    discovery_values = discovery_expr.loc[gene, meta_discovery.index].astype(float).to_numpy()
    validation_values = validation_expr.loc[gene, meta_validation.index].astype(float).to_numpy()
    discovery_auc = roc_auc_score(y_discovery, discovery_values)
    validation_auc = roc_auc_score(y_validation, validation_values)
    rows.append(
        {
            "gene": gene,
            "discovery_log2FC": float(
                merged.loc[merged["gene"].eq(gene), "log2FC_discovery"].iloc[0]
            ),
            "validation_log2FC": float(
                merged.loc[merged["gene"].eq(gene), "log2FC_validation"].iloc[0]
            ),
            "same_direction": bool(
                nonzero.loc[nonzero["gene"].eq(gene), "direction_concordant"].iloc[0]
            ),
            "discovery_univariate_AUC": float(discovery_auc),
            "validation_univariate_AUC": float(validation_auc),
        }
    )

pd.DataFrame(rows).to_csv(
    RESULTS / "candidate_external_consistency.csv",
    index=False,
    encoding="utf-8-sig",
)
pd.DataFrame(
    [
        {
            "genes_compared": len(nonzero),
            "direction_concordant": concordant,
            "direction_discordant": discordant,
            "concordance_rate": concordant / len(nonzero),
            "spearman_rho": correlation.statistic,
            "spearman_p": correlation.pvalue,
            "sign_test_p": sign_test.pvalue,
        }
    ]
).to_csv(RESULTS / "cross_dataset_consistency_summary.csv", index=False, encoding="utf-8-sig")

print("跨数据集一致性：")
print(pd.read_csv(RESULTS / "cross_dataset_consistency_summary.csv").to_string(index=False))
print("\n最终候选基因外部一致性：")
print(pd.read_csv(RESULTS / "candidate_external_consistency.csv").to_string(index=False))
