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
RESULTS = ROOT / "results"
WORK = ROOT / "work"
CACHE = WORK / "singlecell_full_raw.h5ad"
ENRICHR = "https://maayanlab.cloud/Enrichr"
SEED = 20261202

EPITHELIAL_MARKERS = ["EPCAM", "KRT8", "KRT18", "KRT19", "CDH1", "CLDN4", "CLDN7"]
PROGRAMS = {
    "One-carbon metabolism": [
        "MTHFD2", "MTHFD1", "MTHFD1L", "SHMT2", "GART", "PHGDH",
        "PSAT1", "MTR", "DHFR", "MTHFR",
    ],
    "Oxidative stress": [
        "SOD2", "GPX4", "NQO1", "HMOX1", "NFE2L2", "TXN", "TXNIP",
    ],
    "Senescence/SASP": ["CDKN1A", "CDKN2A", "IL6", "CXCL8", "MMP3", "MMP13"],
    "Matrix catabolic": ["MMP3", "MMP13", "ADAMTS4", "ADAMTS5", "IL6", "CXCL8"],
}

LR_PAIRS = [
    ("MIF", ["CD74", "CXCR4"]),
    ("TGFB1", ["TGFBR1", "TGFBR2"]),
    ("IL6", ["IL6R", "IL6ST"]),
    ("CXCL8", ["CXCR1", "CXCR2"]),
    ("SPP1", ["CD44"]),
    ("FN1", ["CD44"]),
    ("ANXA1", ["FPR1"]),
    ("LGALS9", ["CD44"]),
    ("VIM", ["CD44"]),
]


def fdr(values: np.ndarray) -> np.ndarray:
    return false_discovery_control(np.clip(values, 0, 1), method="bh")


def load_single_cell() -> ad.AnnData:
    raw = ad.read_h5ad(CACHE)
    cells = pd.read_csv(RESULTS / "singlecell_full_cells.csv.gz")
    raw = raw[raw.obs_names.isin(cells["cell"])].copy()
    annotations = cells.set_index("cell")
    raw.obs = raw.obs.drop(columns=["sample", "group"], errors="ignore").join(
        annotations[["sample", "group", "cell_type", "leiden"]]
    )
    sc.pp.normalize_total(raw, target_sum=10_000)
    sc.pp.log1p(raw)
    return raw


def summarize_mthfd2(data: ad.AnnData) -> tuple[pd.DataFrame, pd.DataFrame]:
    available = [gene for gene in EPITHELIAL_MARKERS if gene in data.var_names]
    sc.tl.score_genes(data, available, score_name="epithelial_score", random_state=SEED)
    mthfd2 = data[:, "MTHFD2"].X
    data.obs["MTHFD2"] = (
        mthfd2.toarray().ravel() if sp.issparse(mthfd2) else np.asarray(mthfd2).ravel()
    )
    data.obs["MTHFD2_detected"] = data.obs["MTHFD2"].gt(0)

    rows = []
    for (sample, group, cell_type), frame in data.obs.groupby(
        ["sample", "group", "cell_type"], observed=True
    ):
        rows.append(
            {
                "sample": sample,
                "group": group,
                "cell_type": cell_type,
                "cells": len(frame),
                "MTHFD2_mean": float(frame["MTHFD2"].mean()),
                "MTHFD2_detected_fraction": float(frame["MTHFD2_detected"].mean()),
                "epithelial_score": float(frame["epithelial_score"].mean()),
            }
        )
    summary = pd.DataFrame(rows)

    tests = []
    for cell_type, frame in summary.groupby("cell_type", observed=True):
        mild = frame.loc[frame["group"].eq("M"), "MTHFD2_mean"]
        severe = frame.loc[frame["group"].eq("S"), "MTHFD2_mean"]
        statistic, p_value = ttest_ind(mild, severe, equal_var=False)
        tests.append(
            {
                "cell_type": cell_type,
                "M_mean": float(mild.mean()),
                "S_mean": float(severe.mean()),
                "difference_M_minus_S": float(mild.mean() - severe.mean()),
                "t": float(statistic),
                "p": float(p_value),
            }
        )
    tests = pd.DataFrame(tests)
    tests["adjusted_p"] = fdr(tests["p"].fillna(1).to_numpy())
    return summary, tests


def sample_centered_associations(data: ad.AnnData) -> pd.DataFrame:
    sender_pool = data[
        data.obs["cell_type"].isin(["NP-like", "Fibroblast-like"])
    ].copy()
    sender_pool.obs["epithelial_like"] = (
        sender_pool.obs["epithelial_score"]
        >= sender_pool.obs.groupby("sample")["epithelial_score"].transform("median")
    )
    selected = sender_pool[
        sender_pool.obs["cell_type"].eq("NP-like") | sender_pool.obs["epithelial_like"]
    ].copy()
    genes = np.asarray(selected.var_names)
    anchor_index = int(np.where(genes == "MTHFD2")[0][0])
    fisher_z = np.zeros(selected.n_vars)
    weight = np.zeros(selected.n_vars)
    samples = selected.obs["sample"].astype(str).to_numpy()
    for sample in sorted(np.unique(samples)):
        subset = selected[samples == sample]
        matrix = subset.X.tocsr()
        anchor = matrix[:, anchor_index].toarray().ravel().astype(float)
        centered_anchor = anchor - anchor.mean()
        denominator_x = float(centered_anchor @ centered_anchor)
        if denominator_x <= 0 or subset.n_obs <= 5:
            continue
        covariance = matrix.T.dot(centered_anchor)
        sums = np.asarray(matrix.sum(axis=0)).ravel()
        squares = np.asarray(matrix.multiply(matrix).sum(axis=0)).ravel()
        denominator_gene = squares - sums**2 / subset.n_obs
        valid = denominator_gene > 1e-12
        correlation = np.zeros(selected.n_vars)
        correlation[valid] = np.asarray(covariance).ravel()[valid] / np.sqrt(
            denominator_gene[valid] * denominator_x
        )
        correlation = np.clip(correlation, -0.999999, 0.999999)
        effective_n = subset.n_obs - 3
        fisher_z[valid] += effective_n * np.arctanh(correlation[valid])
        weight[valid] += effective_n
    pooled = np.divide(fisher_z, weight, out=np.zeros_like(fisher_z), where=weight > 0)
    z_value = pooled * np.sqrt(weight)
    from scipy.stats import norm

    frame = pd.DataFrame(
        {
            "gene": genes,
            "pooled_spearman_rho": np.tanh(pooled),
            "z": z_value,
            "p": 2 * norm.sf(np.abs(z_value)),
            "samples_used": np.sum(weight > 0),
        }
    )
    frame = frame[frame["gene"].ne("MTHFD2")].copy()
    frame["adjusted_p"] = fdr(frame["p"].to_numpy())
    return frame.sort_values("p")


def program_perturbation(data: ad.AnnData) -> pd.DataFrame:
    pool = data[
        data.obs["cell_type"].isin(["NP-like", "Fibroblast-like"])
    ].copy()
    pool.obs["epithelial_like"] = (
        pool.obs["epithelial_score"]
        >= pool.obs.groupby("sample")["epithelial_score"].transform("median")
    )
    pool = pool[
        pool.obs["cell_type"].eq("NP-like") | pool.obs["epithelial_like"]
    ].copy()
    available = set(pool.var_names)
    for program, genes in PROGRAMS.items():
        genes = [gene for gene in genes if gene in available]
        sc.tl.score_genes(pool, genes, score_name=f"program::{program}", random_state=SEED)
    mthfd2 = pool[:, "MTHFD2"].X
    pool.obs["MTHFD2"] = (
        mthfd2.toarray().ravel() if sp.issparse(mthfd2) else np.asarray(mthfd2).ravel()
    )
    observed = float(pool.obs["MTHFD2"].mean())
    high = float(pool.obs["MTHFD2"].quantile(0.9))
    rows = []
    for program in PROGRAMS:
        column = f"program::{program}"
        model = smf.ols(f"Q('{column}') ~ MTHFD2 + C(sample)", data=pool.obs).fit(
            cov_type="cluster", cov_kwds={"groups": pool.obs["sample"]}
        )
        rows.append(
            {
                "program": program,
                "coefficient": float(model.params["MTHFD2"]),
                "p": float(model.pvalues["MTHFD2"]),
                "observed_mean": float(pool.obs[column].mean()),
                "knockdown_mean": float(
                    model.predict(pd.DataFrame({"MTHFD2": [0.0], "sample": [pool.obs["sample"].iloc[0]]}))[0]
                ),
                "overexpression_mean": float(
                    model.predict(pd.DataFrame({"MTHFD2": [high], "sample": [pool.obs["sample"].iloc[0]]}))[0]
                ),
            }
        )
    result = pd.DataFrame(rows)
    result["adjusted_p"] = fdr(result["p"].fillna(1).to_numpy())
    return result


def communication_analysis(data: ad.AnnData) -> pd.DataFrame:
    pool = data[
        data.obs["cell_type"].isin(["NP-like", "Fibroblast-like", "Myeloid-like", "Macrophage"])
    ].copy()
    pool.obs["epithelial_like"] = (
        pool.obs["epithelial_score"]
        >= pool.obs.groupby("sample")["epithelial_score"].transform("median")
    )
    pool.obs["sender_class"] = np.where(
        pool.obs["cell_type"].eq("NP-like") | pool.obs["epithelial_like"],
        "Epithelial/NP-like",
        "Myeloid",
    )
    rows = []
    samples = sorted(pool.obs["sample"].unique())
    for ligand, receptors in LR_PAIRS:
        if ligand not in pool.var_names or not all(r in pool.var_names for r in receptors):
            continue
        for sample in samples:
            subset = pool[pool.obs["sample"].eq(sample)]
            sender = subset[subset.obs["sender_class"].eq("Epithelial/NP-like")]
            receiver = subset[subset.obs["sender_class"].eq("Myeloid")]
            if sender.n_obs == 0 or receiver.n_obs == 0:
                continue
            ligand_expression = np.asarray(
                sender[:, ligand].X.mean()
            ).ravel()[0]
            receptor_values = [
                np.asarray(receiver[:, receptor].X.mean()).ravel()[0]
                for receptor in receptors
            ]
            rows.append(
                {
                    "sample": sample,
                    "group": subset.obs["group"].iloc[0],
                    "ligand": ligand,
                    "receptors": "+".join(receptors),
                    "communication_score": float(
                        ligand_expression * np.mean(receptor_values)
                    ),
                }
            )
    frame = pd.DataFrame(rows)
    tests = []
    for (ligand, receptors), subset in frame.groupby(["ligand", "receptors"]):
        mild = subset.loc[subset["group"].eq("M"), "communication_score"]
        severe = subset.loc[subset["group"].eq("S"), "communication_score"]
        if len(mild) < 2 or len(severe) < 2:
            continue
        statistic, p_value = ttest_ind(mild, severe, equal_var=False)
        tests.append(
            {
                "ligand": ligand,
                "receptors": receptors,
                "M_mean": float(mild.mean()),
                "S_mean": float(severe.mean()),
                "difference_M_minus_S": float(mild.mean() - severe.mean()),
                "t": float(statistic),
                "p": float(p_value),
            }
        )
    result = pd.DataFrame(tests)
    return result.sort_values("p")


def enrichr_submit(genes: list[str], label: str) -> int:
    boundary = f"----CodexBoundary{uuid.uuid4().hex}"
    chunks = []
    for name, value in {"list": "\n".join(genes), "description": label}.items():
        chunks.append(
            (
                f"--{boundary}\r\n"
                f'Content-Disposition: form-data; name="{name}"\r\n\r\n'
                f"{value}\r\n"
            ).encode()
        )
    chunks.append(f"--{boundary}--\r\n".encode())
    request = urllib.request.Request(
        f"{ENRICHR}/addList",
        data=b"".join(chunks),
        headers={"Content-Type": f"multipart/form-data; boundary={boundary}"},
    )
    with urllib.request.urlopen(request, timeout=300) as response:
        return int(json.loads(response.read().decode())["userListId"])


def enrichr_fetch(user_list_id: int, library: str) -> pd.DataFrame:
    query = urllib.parse.urlencode({"userListId": user_list_id, "backgroundType": library})
    for attempt in range(3):
        try:
            with urllib.request.urlopen(f"{ENRICHR}/enrich?{query}", timeout=300) as response:
                result = json.loads(response.read().decode())
            return pd.DataFrame(
                result.get(library, []),
                columns=[
                    "rank", "term", "p_value", "z_score", "combined_score", "genes",
                    "adjusted_p", "old_p_value", "old_adjusted_p",
                ],
            ).sort_values("adjusted_p")
        except Exception:
            if attempt == 2:
                raise
            time.sleep(3)


def mthfd2_cmap(signature: pd.DataFrame) -> pd.DataFrame:
    positive = signature.loc[signature["pooled_spearman_rho"] > 0].head(150)["gene"].tolist()
    negative = signature.loc[signature["pooled_spearman_rho"] < 0].head(150)["gene"].tolist()
    positive_id = enrichr_submit(positive, "MTHFD2 virtual knockout down signature")
    negative_id = enrichr_submit(negative, "MTHFD2 virtual knockout up signature")
    hits = []
    for library in ["Drug_Perturbations_from_GEO_up", "Drug_Perturbations_from_GEO_down"]:
        hits.append(enrichr_fetch(positive_id, library))
        hits.append(enrichr_fetch(negative_id, library))
    result = pd.concat(hits, ignore_index=True)
    return result.sort_values(["adjusted_p", "p_value"]).head(300)


def main() -> None:
    validation = []
    for file, cohort in [
        ("GSE70362_NP_all_DEGs.csv", "GSE70362"),
        ("GSE186542_all_DEGs.csv", "GSE186542"),
    ]:
        frame = pd.read_csv(RESULTS / file)
        row = frame[frame["gene"].astype(str).str.upper().eq("MTHFD2")]
        if len(row):
            validation.append(
                {
                    "cohort": cohort,
                    "available": True,
                    "log2FC": float(row["log2FC"].iloc[0]),
                    "p": float(row["p"].iloc[0]),
                    "adjusted_p": float(row["adj.P"].iloc[0]),
                }
            )
    validation.append(
        {
            "cohort": "GSE56081",
            "available": False,
            "log2FC": np.nan,
            "p": np.nan,
            "adjusted_p": np.nan,
        }
    )
    pd.DataFrame(validation).to_csv(
        RESULTS / "MTHFD2_multi_cohort_validation.csv",
        index=False,
        encoding="utf-8-sig",
    )

    data = load_single_cell()
    summary, tests = summarize_mthfd2(data)
    summary.to_csv(RESULTS / "MTHFD2_singlecell_by_sample.csv", index=False)
    tests.to_csv(RESULTS / "MTHFD2_singlecell_tests.csv", index=False)
    signature = sample_centered_associations(data)
    signature.to_csv(RESULTS / "MTHFD2_virtual_knockout_signature.csv", index=False)
    perturbation = program_perturbation(data)
    perturbation.to_csv(
        RESULTS / "MTHFD2_virtual_perturbation.csv", index=False
    )
    communication = communication_analysis(data)
    communication.to_csv(
        RESULTS / "MTHFD2_epithelial_myeloid_communication.csv",
        index=False,
    )
    try:
        cmap = mthfd2_cmap(signature)
        cmap.to_csv(RESULTS / "MTHFD2_CMap_candidates.csv", index=False)
    except Exception as error:
        pd.DataFrame({"error": [str(error)]}).to_csv(
            RESULTS / "MTHFD2_CMap_error.csv", index=False
        )

    run_summary = {
        "multi_cohort_assessable": int(sum(row["available"] for row in validation)),
        "single_cells": int(data.n_obs),
        "communication_pairs_tested": int(len(communication)),
        "virtual_programs": int(len(perturbation)),
    }
    (RESULTS / "MTHFD2_pipeline_summary.json").write_text(
        json.dumps(run_summary, indent=2), encoding="utf-8"
    )
    print(json.dumps(run_summary, indent=2))


if __name__ == "__main__":
    main()
