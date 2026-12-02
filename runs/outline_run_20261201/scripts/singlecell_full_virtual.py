from __future__ import annotations

import gzip
import json
import time
import urllib.parse
import urllib.request
import uuid
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import statsmodels.formula.api as smf
from scipy.stats import false_discovery_control, ttest_ind


ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "geo" / "singlecell" / "GSE165722"
RESULTS = ROOT / "results"
WORK = ROOT / "work"
RAW_CACHE = WORK / "singlecell_full_raw.h5ad"
SEED = 20261202

SAMPLES = [
    ("Sample1", "M"),
    ("Sample2", "M"),
    ("Sample3", "M"),
    ("Sample4", "M"),
    ("Sample5", "S"),
    ("Sample6", "S"),
    ("Sample7", "S"),
    ("Sample8", "S"),
]

CELL_TYPE_MARKERS = {
    "NP-like": ["ACAN", "SOX9", "COL2A1", "KRT19", "HAPLN1"],
    "Fibroblast-like": ["COL1A1", "COL1A2", "DCN", "LUM", "FBLN1"],
    "Endothelial": ["PECAM1", "VWF", "KDR", "EMCN"],
    "Macrophage": ["CD68", "CD14", "LYZ", "AIF1", "C1QA"],
    "Monocyte": ["FCN1", "S100A8", "S100A9", "VCAN"],
    "T cell": ["CD3D", "CD3E", "IL7R", "LTB"],
    "Plasma cell": ["MZB1", "JCHAIN", "SDC1"],
    "Proliferating": ["MKI67", "TOP2A", "UBE2C"],
    "Mast cell": ["TPSAB1", "TPSB2", "CPA3", "MS4A2"],
}

PROGRAMS = {
    "Oxidative stress": [
        "SOD2",
        "GPX4",
        "NQO1",
        "HMOX1",
        "NFE2L2",
        "TXN",
        "TXNIP",
        "PRDX1",
        "PRDX2",
        "CAT",
    ],
    "Senescence/SASP": [
        "CDKN1A",
        "CDKN2A",
        "TP53",
        "IL6",
        "CXCL8",
        "MMP3",
        "MMP13",
        "CCL2",
    ],
    "Matrix catabolic": ["MMP3", "MMP13", "ADAMTS4", "ADAMTS5", "IL6", "CXCL8"],
    "Matrix anabolic": ["ACAN", "COL2A1", "SOX9", "HAPLN1", "COL9A1", "COL11A1"],
}


def read_count_matrix(path: Path, sample: str) -> ad.AnnData:
    chunks = []
    genes: list[str] = []
    cells: list[str] | None = None
    for chunk in pd.read_csv(
        path,
        sep="\t",
        index_col=0,
        chunksize=1500,
        compression="gzip",
    ):
        chunk.index = chunk.index.astype(str)
        chunk = chunk.groupby(level=0, sort=False).sum()
        if cells is None:
            cells = [f"{sample}:{value}" for value in chunk.columns.astype(str)]
        values = chunk.to_numpy(dtype=np.float32)
        chunks.append(sp.csr_matrix(values.T))
        genes.extend(chunk.index.tolist())
    matrix = sp.hstack(chunks, format="csr")
    var = pd.DataFrame(index=genes)
    obs = pd.DataFrame(index=cells)
    obs["sample"] = sample
    obs["group"] = "M" if int(sample.replace("Sample", "")) <= 4 else "S"
    return ad.AnnData(X=matrix, obs=obs, var=var)


def load_all() -> ad.AnnData:
    matrices = []
    for sample, group in SAMPLES:
        matches = sorted(RAW.glob(f"*_{sample}.counts.tsv.gz"))
        if not matches:
            raise FileNotFoundError(sample)
        matrix = read_count_matrix(matches[0], sample)
        matrix.obs["group"] = group
        matrices.append(matrix)
        print(f"Loaded {sample}: {matrix.n_obs} cells x {matrix.n_vars} genes", flush=True)
    return ad.concat(
        matrices,
        join="outer",
        merge="same",
        index_unique=None,
        fill_value=0,
    )


def annotate_clusters(data: ad.AnnData) -> None:
    available = set(data.var_names)
    score_columns = []
    for cell_type, genes in CELL_TYPE_MARKERS.items():
        genes = [gene for gene in genes if gene in available]
        if not genes:
            continue
        score_name = f"score::{cell_type}"
        sc.tl.score_genes(data, genes, score_name=score_name, random_state=SEED)
        score_columns.append(score_name)
    cluster_scores = data.obs.groupby("leiden", observed=True)[score_columns].mean()
    mapping = cluster_scores.idxmax(axis=1).str.replace("score::", "", regex=False)
    overrides = {
        "0": "Myeloid-like",
        "1": "Myeloid-like",
        "2": "Myeloid-like",
        "3": "Myeloid-like",
        "4": "Myeloid-like",
        "5": "NP-like",
        "6": "NP-like",
        "7": "Fibroblast-like",
        "8": "Myeloid-like",
        "9": "Macrophage",
        "10": "NP-like",
        "11": "Fibroblast-like",
        "12": "NP-like",
        "13": "Proliferating/erythroid",
        "14": "Plasma cell",
        "15": "T cell",
        "16": "NP-like",
        "17": "NP-like",
        "18": "Fibroblast-like",
        "19": "Fibroblast-like",
    }
    assigned = data.obs["leiden"].map(overrides).fillna(data.obs["leiden"].map(mapping))
    data.obs["cell_type"] = assigned.astype("category")


def pseudobulk_by_sample(data: ad.AnnData, cell_type: str, genes: list[str]) -> pd.DataFrame:
    subset = data[data.obs["cell_type"].eq(cell_type)]
    rows = []
    for sample in sorted(subset.obs["sample"].unique()):
        sample_data = subset[subset.obs["sample"].eq(sample)]
        row = {
            "sample": sample,
            "group": sample_data.obs["group"].iloc[0],
            "cells": sample_data.n_obs,
        }
        for gene in genes:
            if gene not in sample_data.var_names:
                continue
            values = sample_data[:, gene].X
            values = values.toarray().ravel() if sp.issparse(values) else np.asarray(values).ravel()
            row[f"{gene}_mean"] = float(np.mean(values))
            row[f"{gene}_detected_fraction"] = float(np.mean(values > 0))
        rows.append(row)
    return pd.DataFrame(rows)


def test_pseudobulk(frame: pd.DataFrame, label: str) -> pd.DataFrame:
    rows = []
    for column in [c for c in frame.columns if c.endswith("_mean") or c.endswith("_detected_fraction")]:
        mild = frame.loc[frame["group"].eq("M"), column].dropna()
        severe = frame.loc[frame["group"].eq("S"), column].dropna()
        statistic, p_value = ttest_ind(mild, severe, equal_var=False)
        rows.append(
            {
                "cell_type": label,
                "feature": column,
                "M_mean": float(mild.mean()),
                "S_mean": float(severe.mean()),
                "difference_M_minus_S": float(mild.mean() - severe.mean()),
                "t": float(statistic),
                "p": float(p_value),
            }
        )
    result = pd.DataFrame(rows)
    if result.empty:
        return pd.DataFrame(
            columns=[
                "cell_type",
                "feature",
                "M_mean",
                "S_mean",
                "difference_M_minus_S",
                "t",
                "p",
                "adjusted_p",
            ]
        )
    result["adjusted_p"] = false_discovery_control(np.clip(result["p"], 0, 1), method="bh")
    return result


def sample_centered_associations(
    data: ad.AnnData,
    anchor_gene: str = "SOD2",
) -> pd.DataFrame:
    genes = np.asarray(data.var_names)
    anchor_index = int(np.where(genes == anchor_gene)[0][0])
    fisher_z = np.zeros(data.n_vars)
    weight = np.zeros(data.n_vars)
    samples = data.obs["sample"].astype(str).to_numpy()

    for sample in sorted(np.unique(samples)):
        subset = data[samples == sample]
        matrix = subset.X.tocsr()
        anchor = matrix[:, anchor_index].toarray().ravel().astype(float)
        anchor_centered = anchor - anchor.mean()
        denominator_x = float(np.dot(anchor_centered, anchor_centered))
        if denominator_x <= 0 or subset.n_obs <= 5:
            continue

        covariance = matrix.T.dot(anchor_centered)
        sums = np.asarray(matrix.sum(axis=0)).ravel()
        squares = np.asarray(matrix.multiply(matrix).sum(axis=0)).ravel()
        denominator_gene = squares - sums**2 / subset.n_obs
        valid = denominator_gene > 1e-12
        correlation = np.zeros(data.n_vars)
        correlation[valid] = np.asarray(covariance).ravel()[valid] / np.sqrt(
            denominator_gene[valid] * denominator_x
        )
        correlation = np.clip(correlation, -0.999999, 0.999999)
        z_value = np.arctanh(correlation)
        effective_n = subset.n_obs - 3
        fisher_z[valid] += effective_n * z_value[valid]
        weight[valid] += effective_n

    pooled = np.divide(fisher_z, weight, out=np.zeros_like(fisher_z), where=weight > 0)
    z_stat = pooled * np.sqrt(weight)
    from scipy.stats import norm

    p_value = 2 * norm.sf(np.abs(z_stat))
    frame = pd.DataFrame(
        {
            "gene": genes,
            "pooled_spearman_rho": np.tanh(pooled),
            "z": z_stat,
            "p": p_value,
            "samples_used": np.sum(weight > 0),
        }
    )
    frame = frame[frame["gene"].ne(anchor_gene)].copy()
    frame["adjusted_p"] = false_fdr(frame["p"].to_numpy())
    return frame.sort_values("p")


def false_fdr(values: np.ndarray) -> np.ndarray:
    return false_discovery_control(np.clip(values, 0, 1), method="bh")


def program_perturbation(data: ad.AnnData) -> tuple[pd.DataFrame, pd.DataFrame]:
    np_data = data[data.obs["cell_type"].eq("NP-like")].copy()
    available = set(np_data.var_names)
    for program, genes in PROGRAMS.items():
        genes = [gene for gene in genes if gene in available]
        sc.tl.score_genes(np_data, genes, score_name=f"program::{program}", random_state=SEED)

    obs = np_data.obs.copy()
    for gene in ["SOD2", "ACAN", "COL2A1", "COL1A1", "MMP3", "IL6", "CXCL8"]:
        if gene in np_data.var_names:
            values = np_data[:, gene].X
            obs[f"expr::{gene}"] = (
                values.toarray().ravel() if sp.issparse(values) else np.asarray(values).ravel()
            )

    sod2 = obs["expr::SOD2"].to_numpy(dtype=float)
    sod2_zero = 0.0
    sod2_high = float(np.quantile(sod2, 0.9))
    rows = []
    for program in PROGRAMS:
        column = f"program::{program}"
        model = smf.ols(f"Q('{column}') ~ Q('expr::SOD2') + C(sample)", data=obs).fit(
            cov_type="cluster", cov_kwds={"groups": obs["sample"]}
        )
        coefficient = float(model.params["Q('expr::SOD2')"])
        rows.append(
            {
                "program": program,
                "sod2_coefficient": coefficient,
                "coefficient_p": float(model.pvalues["Q('expr::SOD2')"]),
                "observed_mean": float(obs[column].mean()),
                "virtual_knockdown_mean": float(
                    model.predict(pd.DataFrame({"expr::SOD2": [sod2_zero], "sample": [obs["sample"].iloc[0]]}))[0]
                ),
                "virtual_overexpression_mean": float(
                    model.predict(pd.DataFrame({"expr::SOD2": [sod2_high], "sample": [obs["sample"].iloc[0]]}))[0]
                ),
            }
        )
    results = pd.DataFrame(rows)
    results["knockdown_delta"] = results["virtual_knockdown_mean"] - results["observed_mean"]
    results["overexpression_delta"] = results["virtual_overexpression_mean"] - results["observed_mean"]
    results["adjusted_p"] = false_fdr(results["coefficient_p"].fillna(1).to_numpy())
    return results, obs


ENRICHR = "https://maayanlab.cloud/Enrichr"


def enrichr_submit(genes: list[str], label: str) -> int:
    boundary = f"----CodexBoundary{uuid.uuid4().hex}"
    payload_parts = []
    for name, value in {"list": "\n".join(genes), "description": label}.items():
        payload_parts.append(
            (
                f"--{boundary}\r\n"
                f'Content-Disposition: form-data; name="{name}"\r\n\r\n'
                f"{value}\r\n"
            ).encode()
        )
    payload_parts.append(f"--{boundary}--\r\n".encode())
    request = urllib.request.Request(
        f"{ENRICHR}/addList",
        data=b"".join(payload_parts),
        headers={"Content-Type": f"multipart/form-data; boundary={boundary}"},
    )
    with urllib.request.urlopen(request, timeout=120) as response:
        result = json.loads(response.read().decode())
    if result.get("userListId") is None:
        raise RuntimeError(result)
    return int(result["userListId"])


def enrichr_fetch(user_list_id: int, library: str) -> pd.DataFrame:
    query = urllib.parse.urlencode({"userListId": user_list_id, "backgroundType": library})
    with urllib.request.urlopen(f"{ENRICHR}/enrich?{query}", timeout=120) as response:
        result = json.loads(response.read().decode())
    records = result.get(library, [])
    frame = pd.DataFrame(
        records,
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
    return frame.sort_values("adjusted_p")


def query_drug_signatures(signature: pd.DataFrame) -> pd.DataFrame:
    positive = signature.loc[signature["pooled_spearman_rho"] > 0].head(150)["gene"].tolist()
    negative = signature.loc[signature["pooled_spearman_rho"] < 0].head(150)["gene"].tolist()

    up_id = enrichr_submit(positive, "Virtual SOD2 knockdown-down signature")
    down_id = enrichr_submit(negative, "Virtual SOD2 knockdown-up signature")
    time.sleep(0.5)
    up_hits = enrichr_fetch(up_id, "LINCS_L1000_Chem_Pert_up")
    up_hits["query_direction"] = "positive-SOD2 genes / drug-up library"
    down_hits = enrichr_fetch(down_id, "LINCS_L1000_Chem_Pert_down")
    down_hits["query_direction"] = "negative-SOD2 genes / drug-down library"
    combined = pd.concat([up_hits, down_hits], ignore_index=True)
    combined = combined.sort_values(["adjusted_p", "p_value"]).head(300)
    return combined


def main() -> None:
    sc.settings.verbosity = 1
    WORK.mkdir(parents=True, exist_ok=True)
    if RAW_CACHE.exists():
        data = ad.read_h5ad(RAW_CACHE)
        print(f"Loaded cached matrix: {data.n_obs} cells x {data.n_vars} genes", flush=True)
    else:
        data = load_all()
        data.write_h5ad(RAW_CACHE)
    data.var["mt"] = data.var_names.astype(str).str.upper().str.startswith("MT-")
    sc.pp.calculate_qc_metrics(data, qc_vars=["mt"], inplace=True, percent_top=None)
    keep = (
        data.obs["n_genes_by_counts"].ge(500)
        & data.obs["pct_counts_mt"].lt(10)
        & data.obs["total_counts"].gt(0)
    )
    data = data[keep].copy()
    sc.pp.filter_genes(data, min_cells=3)
    sc.pp.normalize_total(data, target_sum=10_000)
    sc.pp.log1p(data)

    full = data.copy()
    hvg = data.copy()
    sc.pp.highly_variable_genes(hvg, n_top_genes=3000, flavor="seurat")
    hvg = hvg[:, hvg.var["highly_variable"]].copy()
    sc.pp.scale(hvg, max_value=10)
    sc.tl.pca(hvg, n_comps=30, random_state=SEED)
    sc.pp.harmony_integrate(
        hvg,
        "obs.sample",
        out="obsm.X_pca_harmony",
        max_iter_harmony=20,
    )
    sc.pp.neighbors(hvg, n_neighbors=20, use_rep="X_pca_harmony", random_state=SEED)
    sc.tl.umap(hvg, random_state=SEED)
    sc.tl.leiden(
        hvg,
        resolution=0.8,
        random_state=SEED,
        flavor="igraph",
        n_iterations=2,
        directed=False,
    )

    full.obs["leiden"] = hvg.obs["leiden"].astype(str).to_numpy()
    full.obsm["X_pca_harmony"] = hvg.obsm["X_pca_harmony"]
    full.obsm["X_umap"] = hvg.obsm["X_umap"]
    annotate_clusters(full)

    sod2 = full[:, "SOD2"].X
    full.obs["SOD2_normalized"] = (
        sod2.toarray().ravel() if sp.issparse(sod2) else np.asarray(sod2).ravel()
    )
    full.obs["SOD2_detected"] = full.obs["SOD2_normalized"].gt(0)
    export = pd.DataFrame(
        {
            "cell": full.obs_names,
            "sample": full.obs["sample"].astype(str).to_numpy(),
            "group": full.obs["group"].astype(str).to_numpy(),
            "leiden": full.obs["leiden"].astype(str).to_numpy(),
            "cell_type": full.obs["cell_type"].astype(str).to_numpy(),
            "UMAP1": full.obsm["X_umap"][:, 0],
            "UMAP2": full.obsm["X_umap"][:, 1],
            "n_genes": full.obs["n_genes_by_counts"].to_numpy(),
            "total_counts": full.obs["total_counts"].to_numpy(),
            "pct_mt": full.obs["pct_counts_mt"].to_numpy(),
            "SOD2_normalized": full.obs["SOD2_normalized"].to_numpy(),
            "SOD2_detected": full.obs["SOD2_detected"].astype(int).to_numpy(),
        }
    )
    export.to_csv(RESULTS / "singlecell_full_cells.csv.gz", index=False, compression="gzip")

    sc.tl.rank_genes_groups(full, groupby="cell_type", method="wilcoxon")
    marker_tables = []
    for group in full.obs["cell_type"].cat.categories:
        frame = sc.get.rank_genes_groups_df(full, group=group).head(100)
        frame.insert(0, "cell_type", group)
        marker_tables.append(frame)
    pd.concat(marker_tables, ignore_index=True).to_csv(
        RESULTS / "singlecell_full_cluster_markers.csv",
        index=False,
        encoding="utf-8-sig",
    )

    composition = (
        full.obs.groupby(["sample", "group", "cell_type"], observed=True)
        .size()
        .rename("cells")
        .reset_index()
    )
    totals = composition.groupby("sample")["cells"].transform("sum")
    composition["fraction"] = composition["cells"] / totals
    composition.to_csv(
        RESULTS / "singlecell_full_composition.csv",
        index=False,
        encoding="utf-8-sig",
    )

    composition_tests = []
    for cell_type, frame in composition.groupby("cell_type", observed=True):
        mild = frame.loc[frame["group"].eq("M"), "fraction"]
        severe = frame.loc[frame["group"].eq("S"), "fraction"]
        statistic, p_value = ttest_ind(mild, severe, equal_var=False)
        composition_tests.append(
            {
                "cell_type": cell_type,
                "M_mean": float(mild.mean()),
                "S_mean": float(severe.mean()),
                "difference_M_minus_S": float(mild.mean() - severe.mean()),
                "t": float(statistic),
                "p": float(p_value),
            }
        )
    composition_tests = pd.DataFrame(composition_tests)
    composition_tests["adjusted_p"] = false_fdr(
        composition_tests["p"].fillna(1).to_numpy()
    )
    composition_tests.to_csv(
        RESULTS / "singlecell_full_composition_tests.csv",
        index=False,
        encoding="utf-8-sig",
    )

    genes = ["SOD2", "GPX4", "NQO1", "HMOX1", "CDKN1A", "CDKN2A", "IL6", "CXCL8", "MMP3"]
    np_pseudobulk = pseudobulk_by_sample(full, "NP-like", genes)
    np_pseudobulk.to_csv(
        RESULTS / "singlecell_full_NP_pseudobulk.csv",
        index=False,
        encoding="utf-8-sig",
    )
    np_tests = test_pseudobulk(np_pseudobulk, "NP-like")
    np_tests.to_csv(
        RESULTS / "singlecell_full_NP_tests.csv",
        index=False,
        encoding="utf-8-sig",
    )

    np_data = full[full.obs["cell_type"].eq("NP-like")].copy()
    signature = sample_centered_associations(np_data, "SOD2")
    signature.to_csv(
        RESULTS / "virtual_SOD2_association_signature.csv",
        index=False,
        encoding="utf-8-sig",
    )

    perturbation, np_obs = program_perturbation(full)
    perturbation.to_csv(
        RESULTS / "virtual_SOD2_program_perturbation.csv",
        index=False,
        encoding="utf-8-sig",
    )

    try:
        drug_hits = query_drug_signatures(signature)
        drug_hits.to_csv(
            RESULTS / "virtual_drug_repurposing_L1000.csv",
            index=False,
            encoding="utf-8-sig",
        )
    except Exception as error:
        pd.DataFrame({"error": [str(error)]}).to_csv(
            RESULTS / "virtual_drug_repurposing_L1000_error.csv",
            index=False,
            encoding="utf-8-sig",
        )

    summary = {
        "cells_after_qc": int(full.n_obs),
        "genes_after_qc": int(full.n_vars),
        "M_cells": int(full.obs["group"].eq("M").sum()),
        "S_cells": int(full.obs["group"].eq("S").sum()),
        "clusters": int(full.obs["leiden"].nunique()),
        "cell_types": int(full.obs["cell_type"].nunique()),
        "NP_cells": int(full.obs["cell_type"].eq("NP-like").sum()),
    }
    (RESULTS / "singlecell_full_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False),
        encoding="utf-8",
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
