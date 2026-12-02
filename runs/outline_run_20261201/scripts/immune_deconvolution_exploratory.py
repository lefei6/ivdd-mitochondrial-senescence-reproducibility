from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import nnls
from scipy.stats import false_discovery_control, pearsonr, ttest_ind


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"

expression = pd.read_csv(
    RESULTS / "GSE70362_NP_expression_log2.csv.gz",
    index_col=0,
)
metadata = pd.read_csv(RESULTS / "bulk_sample_metadata.csv")
metadata = metadata.loc[metadata["dataset"].eq("GSE70362-NP")].set_index("gsm")
signature = pd.read_csv(ROOT / "data" / "immune" / "LM22.txt", sep="\t").set_index("Gene symbol")

common_genes = expression.index.intersection(signature.index)
mix = np.power(2.0, expression.loc[common_genes, metadata.index].astype(float))
sig = signature.loc[common_genes].apply(pd.to_numeric, errors="coerce").fillna(0).clip(lower=0)

fractions = []
for sample in metadata.index:
    coefficients, _ = nnls(sig.to_numpy(), mix[sample].to_numpy())
    total = coefficients.sum()
    fractions.append(
        coefficients / total if total > 0 else np.full(len(coefficients), np.nan)
    )

fraction_frame = pd.DataFrame(fractions, index=metadata.index, columns=sig.columns)
fraction_frame.index.name = "gsm"
fraction_frame.reset_index().to_csv(
    RESULTS / "immune_NNLS_fractions.csv",
    index=False,
    encoding="utf-8-sig",
)

long = fraction_frame.reset_index().melt(
    id_vars="gsm",
    var_name="cell_type",
    value_name="fraction",
)
long["group"] = long["gsm"].map(metadata["group"])

test_rows = []
for cell_type, frame in long.groupby("cell_type"):
    high = frame.loc[frame["group"].eq("High(III-V)"), "fraction"]
    low = frame.loc[frame["group"].eq("Low(I-II)"), "fraction"]
    statistic, p_value = ttest_ind(high, low, equal_var=False)
    test_rows.append(
        {
            "cell_type": cell_type,
            "high_mean": float(high.mean()),
            "low_mean": float(low.mean()),
            "difference_high_minus_low": float(high.mean() - low.mean()),
            "t": float(statistic),
            "p": float(p_value),
        }
    )

tests = pd.DataFrame(test_rows).sort_values("p").reset_index(drop=True)
tests["adjusted_p"] = false_discovery_control(
    tests["p"].fillna(1).clip(0, 1).to_numpy(),
    method="bh",
)
tests.to_csv(
    RESULTS / "immune_NNLS_group_tests.csv",
    index=False,
    encoding="utf-8-sig",
)

sod2 = expression.loc["SOD2", metadata.index].astype(float)
correlations = []
for cell_type in fraction_frame.columns:
    values = fraction_frame[cell_type]
    statistic, p_value = pearsonr(sod2, values)
    correlations.append(
        {
            "cell_type": cell_type,
            "pearson_r": float(statistic),
            "p": float(p_value),
        }
    )
pd.DataFrame(correlations).sort_values("p").to_csv(
    RESULTS / "immune_SOD2_correlations.csv",
    index=False,
    encoding="utf-8-sig",
)
print(f"共同签名基因：{len(common_genes)}")
print(tests.head(10).to_string(index=False))
