from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, spearmanr


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
GRADES = {
    "Sample1": 2,
    "Sample2": 2,
    "Sample3": 3,
    "Sample4": 3,
    "Sample5": 4,
    "Sample6": 4,
    "Sample7": 5,
    "Sample8": 5,
}

all_rows = []
for definition in ["NP_like", "immune_like"]:
    frame = pd.read_csv(RESULTS / f"singlecell_{definition}_pseudobulk.csv")
    frame["grade"] = frame["sample"].map(GRADES)
    for feature in [
        column
        for column in frame.columns
        if column.endswith("_mean") or column.endswith("_detected_fraction")
    ]:
        result = spearmanr(frame["grade"], frame[feature])
        all_rows.append(
            {
                "definition": definition,
                "feature": feature,
                "spearman_rho": float(result.statistic),
                "p": float(result.pvalue),
            }
        )

trends = pd.DataFrame(all_rows)
trends["adjusted_p"] = np.nan
for definition, index in trends.groupby("definition").groups.items():
    subset = trends.loc[index]
    trends.loc[index, "adjusted_p"] = false_discovery_control(
        subset["p"].fillna(1).clip(0, 1).to_numpy(),
        method="bh",
    )
trends.sort_values(["definition", "p"]).to_csv(
    RESULTS / "singlecell_grade_trends.csv",
    index=False,
    encoding="utf-8-sig",
)
print(trends.sort_values(["definition", "p"]).head(20).to_string(index=False))
