from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
SEED = 20261201

fractions = pd.read_csv(RESULTS / "immune_NNLS_fractions.csv", index_col="gsm")
metadata = pd.read_csv(RESULTS / "bulk_sample_metadata.csv")
metadata = metadata.loc[metadata["dataset"].eq("GSE70362-NP")].set_index("gsm")
groups = metadata.loc[fractions.index, "group"].str.startswith("High").astype(int).to_numpy()

rng = np.random.default_rng(SEED)
iterations = 10_000
rows = []
for cell_type in fractions.columns:
    values = fractions[cell_type].to_numpy()
    observed = values[groups == 1].mean() - values[groups == 0].mean()
    null = np.empty(iterations)
    for iteration in range(iterations):
        shuffled = rng.permutation(groups)
        null[iteration] = values[shuffled == 1].mean() - values[shuffled == 0].mean()
    p_value = (np.sum(np.abs(null) >= abs(observed)) + 1) / (iterations + 1)
    rows.append(
        {
            "cell_type": cell_type,
            "difference_high_minus_low": float(observed),
            "permutation_p": float(p_value),
            "null_q025": float(np.quantile(null, 0.025)),
            "null_q975": float(np.quantile(null, 0.975)),
        }
    )

tests = pd.DataFrame(rows).sort_values("permutation_p").reset_index(drop=True)
tests["adjusted_p"] = false_discovery_control(
    tests["permutation_p"].fillna(1).clip(0, 1).to_numpy(),
    method="bh",
)
tests.to_csv(
    RESULTS / "immune_permutation_tests.csv",
    index=False,
    encoding="utf-8-sig",
)
print(tests.head(10).to_string(index=False))
