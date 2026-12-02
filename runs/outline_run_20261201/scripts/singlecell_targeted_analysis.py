from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import ttest_ind


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
SINGLECELL = ROOT / "data" / "geo" / "singlecell" / "GSE165722"

selected = pd.read_csv(RESULTS / "ML_grouped_nested_performance.csv")
feature_genes = selected.loc[0, "final_features"].split(",")
markers = list(
    dict.fromkeys(
        feature_genes
        + [
            "ACAN",
            "SOX9",
            "PTPRC",
            "CD68",
            "COL1A1",
            "PECAM1",
            "CD3D",
            "MS4A1",
            "MZB1",
            "MKI67",
        ]
    )
)

samples = [
    ("Sample1", "M"),
    ("Sample2", "M"),
    ("Sample3", "M"),
    ("Sample4", "M"),
    ("Sample5", "S"),
    ("Sample6", "S"),
    ("Sample7", "S"),
    ("Sample8", "S"),
]

sample_summaries = []
cell_frames = []
for sample_name, group in samples:
    files = sorted(SINGLECELL.glob(f"*_{sample_name}.counts.tsv.gz"))
    if not files:
        raise FileNotFoundError(sample_name)

    total_counts = None
    detected_genes = None
    mitochondrial = None
    marker_counts = {}
    cells = None
    read_rows = 0

    reader = pd.read_csv(
        files[0],
        sep="\t",
        index_col=0,
        chunksize=500,
    )
    for chunk in reader:
        if cells is None:
            cells = chunk.columns.to_numpy()
            total_counts = np.zeros(len(cells))
            detected_genes = np.zeros(len(cells), dtype=np.int32)
            mitochondrial = np.zeros(len(cells))
        values = chunk.to_numpy(dtype=np.float32)
        total_counts += np.nansum(values, axis=0)
        detected_genes += (values > 0).sum(axis=0)
        mito_mask = chunk.index.astype(str).str.upper().str.startswith("MT-")
        if mito_mask.any():
            mitochondrial += np.nansum(values[mito_mask], axis=0)
        for gene in markers:
            if gene in chunk.index:
                marker_counts[gene] = (
                    chunk.loc[gene].to_numpy(dtype=float)
                    if gene in marker_counts
                    else chunk.loc[gene].to_numpy(dtype=float)
                )
        read_rows += len(chunk)

    mito_fraction = np.divide(
        mitochondrial,
        total_counts,
        out=np.zeros_like(total_counts),
        where=total_counts > 0,
    )
    keep = (detected_genes >= 600) & (mito_fraction < 0.08) & (total_counts > 0)

    sample_summary = {
        "sample": sample_name,
        "group": group,
        "genes_in_file": read_rows,
        "cells_before_qc": len(cells),
        "cells_after_qc": int(keep.sum()),
        "median_genes_after_qc": float(np.median(detected_genes[keep])),
        "median_counts_after_qc": float(np.median(total_counts[keep])),
        "median_mito_fraction_after_qc": float(np.median(mito_fraction[keep])),
        "markers_found": ",".join(gene for gene in markers if gene in marker_counts),
    }
    sample_summaries.append(sample_summary)

    frame = pd.DataFrame(
        {
            "cell": cells[keep],
            "sample": sample_name,
            "group": group,
            "total_counts": total_counts[keep],
            "detected_genes": detected_genes[keep],
            "mito_fraction": mito_fraction[keep],
        }
    )
    for gene, counts in marker_counts.items():
        frame[gene] = counts[keep]
    cell_frames.append(frame)

cells = pd.concat(cell_frames, ignore_index=True)

for gene in markers:
    if gene not in cells:
        continue
    cells[f"{gene}_normalized"] = np.log1p(
        cells[gene] / cells["total_counts"] * 10_000
    )
    cells[f"{gene}_detected"] = cells[gene].gt(0)

cells["NP_like"] = (
    cells.get("ACAN", pd.Series(False, index=cells.index)).gt(0)
    | cells.get("SOX9", pd.Series(False, index=cells.index)).gt(0)
)
cells["NP_strict"] = (
    cells.get("ACAN", pd.Series(0, index=cells.index)).gt(0)
    & cells.get("SOX9", pd.Series(0, index=cells.index)).gt(0)
)
cells["immune_like"] = cells.get("PTPRC", pd.Series(0, index=cells.index)).gt(0)
cells.to_csv(
    RESULTS / "singlecell_targeted_cells.csv.gz",
    index=False,
    compression="gzip",
)

sample_summary = pd.DataFrame(sample_summaries)
sample_summary.to_csv(
    RESULTS / "singlecell_sample_qc_summary.csv",
    index=False,
    encoding="utf-8-sig",
)

pseudobulk_rows = []
for (sample, group), frame in cells.groupby(["sample", "group"]):
    row = {
        "sample": sample,
        "group": group,
        "cells": len(frame),
        "NP_like_fraction": float(frame["NP_like"].mean()),
        "NP_strict_fraction": float(frame["NP_strict"].mean()),
        "immune_like_fraction": float(frame["immune_like"].mean()),
    }
    for gene in markers:
        normalized = f"{gene}_normalized"
        detected = f"{gene}_detected"
        if normalized in frame:
            row[f"{gene}_mean"] = float(frame[normalized].mean())
            row[f"{gene}_detected_fraction"] = float(frame[detected].mean())
    pseudobulk_rows.append(row)

pseudobulk = pd.DataFrame(pseudobulk_rows)
pseudobulk.to_csv(
    RESULTS / "singlecell_sample_pseudobulk.csv",
    index=False,
    encoding="utf-8-sig",
)

tests = []
for column in [
    column
    for column in pseudobulk.columns
    if column.endswith("_mean") or column.endswith("_fraction")
]:
    m_values = pseudobulk.loc[pseudobulk["group"].eq("M"), column].dropna()
    s_values = pseudobulk.loc[pseudobulk["group"].eq("S"), column].dropna()
    statistic, p_value = ttest_ind(m_values, s_values, equal_var=False)
    tests.append(
        {
            "feature": column,
            "M_mean": float(m_values.mean()),
            "S_mean": float(s_values.mean()),
            "difference_M_minus_S": float(m_values.mean() - s_values.mean()),
            "t": float(statistic),
            "p": float(p_value),
        }
    )

pd.DataFrame(tests).sort_values("p").to_csv(
    RESULTS / "singlecell_M_vs_S_tests.csv",
    index=False,
    encoding="utf-8-sig",
)


def subset_analysis(mask: pd.Series, label: str) -> None:
    rows = []
    for (sample, group), frame in cells.loc[mask].groupby(["sample", "group"]):
        row = {
            "sample": sample,
            "group": group,
            "cells": len(frame),
        }
        for gene in markers:
            normalized = f"{gene}_normalized"
            detected = f"{gene}_detected"
            if normalized in frame:
                row[f"{gene}_mean"] = float(frame[normalized].mean())
                row[f"{gene}_detected_fraction"] = float(frame[detected].mean())
        rows.append(row)
    pseudobulk_subset = pd.DataFrame(rows)
    pseudobulk_subset.to_csv(
        RESULTS / f"singlecell_{label}_pseudobulk.csv",
        index=False,
        encoding="utf-8-sig",
    )
    subset_tests = []
    for column in [
        column
        for column in pseudobulk_subset.columns
        if column.endswith("_mean") or column.endswith("_detected_fraction")
    ]:
        m_values = pseudobulk_subset.loc[pseudobulk_subset["group"].eq("M"), column].dropna()
        s_values = pseudobulk_subset.loc[pseudobulk_subset["group"].eq("S"), column].dropna()
        statistic, p_value = ttest_ind(m_values, s_values, equal_var=False)
        subset_tests.append(
            {
                "feature": column,
                "M_mean": float(m_values.mean()),
                "S_mean": float(s_values.mean()),
                "difference_M_minus_S": float(m_values.mean() - s_values.mean()),
                "t": float(statistic),
                "p": float(p_value),
            }
        )
    pd.DataFrame(subset_tests).sort_values("p").to_csv(
        RESULTS / f"singlecell_{label}_M_vs_S_tests.csv",
        index=False,
        encoding="utf-8-sig",
    )


subset_analysis(cells["NP_like"], "NP_like")
subset_analysis(cells["immune_like"], "immune_like")
print(sample_summary.to_string(index=False))
print("\nM vs S 最显著指标：")
print(pd.DataFrame(tests).sort_values("p").head(20).to_string(index=False))
