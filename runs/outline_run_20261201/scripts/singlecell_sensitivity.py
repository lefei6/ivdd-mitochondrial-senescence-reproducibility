from pathlib import Path

import pandas as pd
from scipy.stats import fisher_exact, ttest_ind


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"

cells = pd.read_csv(RESULTS / "singlecell_targeted_cells.csv.gz")
markers = [
    "SOD2",
    "ACAN",
    "SOX9",
    "PTPRC",
    "ACLY",
    "ARG2",
    "APEX1",
    "BCL2L1",
    "GPX4",
    "NBR1",
    "NUDT5",
    "POLG",
    "PYCR1",
    "RECQL4",
]
markers = [gene for gene in markers if f"{gene}_normalized" in cells.columns]

masks = {
    "ACAN_positive": cells["ACAN"].gt(0),
    "SOX9_positive": cells["SOX9"].gt(0),
    "NP_like": cells["NP_like"],
    "NP_strict": cells["NP_strict"],
    "immune_like": cells["immune_like"],
}

sample_rows = []
cell_rows = []
for definition, mask in masks.items():
    subset = cells.loc[mask]
    for (sample, group), frame in subset.groupby(["sample", "group"]):
        row = {
            "definition": definition,
            "sample": sample,
            "group": group,
            "cells": len(frame),
        }
        for gene in markers:
            row[f"{gene}_mean"] = float(frame[f"{gene}_normalized"].mean())
            row[f"{gene}_detected_fraction"] = float(frame[f"{gene}_detected"].mean())
        sample_rows.append(row)

    for gene in markers:
        m = subset.loc[subset["group"].eq("M"), f"{gene}_detected"]
        s = subset.loc[subset["group"].eq("S"), f"{gene}_detected"]
        table = [
            [int(m.sum()), int((~m).sum())],
            [int(s.sum()), int((~s).sum())],
        ]
        odds_ratio, p_value = fisher_exact(table)
        cell_rows.append(
            {
                "definition": definition,
                "gene": gene,
                "M_detected_fraction": float(m.mean()),
                "S_detected_fraction": float(s.mean()),
                "odds_ratio": float(odds_ratio),
                "cell_level_fisher_p": float(p_value),
            }
        )

sample_summary = pd.DataFrame(sample_rows)
sample_summary.to_csv(
    RESULTS / "singlecell_sensitivity_sample_summary.csv",
    index=False,
    encoding="utf-8-sig",
)

test_rows = []
for definition, frame in sample_summary.groupby("definition"):
    for column in [
        column
        for column in frame.columns
        if column.endswith("_mean") or column.endswith("_detected_fraction")
    ]:
        m_values = frame.loc[frame["group"].eq("M"), column].dropna()
        s_values = frame.loc[frame["group"].eq("S"), column].dropna()
        statistic, p_value = ttest_ind(m_values, s_values, equal_var=False)
        test_rows.append(
            {
                "definition": definition,
                "feature": column,
                "M_mean": float(m_values.mean()),
                "S_mean": float(s_values.mean()),
                "difference_M_minus_S": float(m_values.mean() - s_values.mean()),
                "t": float(statistic),
                "p": float(p_value),
            }
        )

pd.DataFrame(test_rows).sort_values(["definition", "p"]).to_csv(
    RESULTS / "singlecell_sensitivity_sample_tests.csv",
    index=False,
    encoding="utf-8-sig",
)
pd.DataFrame(cell_rows).to_csv(
    RESULTS / "singlecell_sensitivity_cell_fisher.csv",
    index=False,
    encoding="utf-8-sig",
)
print(sample_summary.groupby("definition")["cells"].sum().to_string())
