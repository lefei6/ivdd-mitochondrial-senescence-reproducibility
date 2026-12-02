from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
SEED = 20261201

metadata = pd.read_csv(RESULTS / "bulk_sample_metadata.csv")
discovery_meta = metadata.loc[metadata["dataset"].eq("GSE70362-NP")].copy()
expression = pd.read_csv(
    RESULTS / "GSE70362_NP_expression_log2.csv.gz",
    index_col=0,
)
performance = pd.read_csv(RESULTS / "ML_grouped_nested_performance.csv")
features = [gene for gene in performance.loc[0, "final_features"].split(",") if gene in expression.index]
x = expression.loc[features, discovery_meta["gsm"]].T.astype(float)
y = discovery_meta["group"].str.startswith("High").astype(int).to_numpy()
groups = discovery_meta["donor"].astype(str).to_numpy()


def grouped_cv_auc(labels: np.ndarray) -> float:
    scores = []
    for repeat in range(10):
        splitter = StratifiedGroupKFold(
            n_splits=5,
            shuffle=True,
            random_state=SEED + repeat,
        )
        for train, test in splitter.split(x, labels, groups):
            if np.unique(labels[train]).size < 2:
                continue
            model = make_pipeline(
                StandardScaler(),
                LogisticRegression(C=0.2, class_weight="balanced", max_iter=10000),
            )
            model.fit(x.iloc[train], labels[train])
            score = model.predict_proba(x.iloc[test])[:, 1]
            if np.unique(labels[test]).size == 2:
                scores.append(roc_auc_score(labels[test], score))
    return float(np.mean(scores)) if scores else np.nan


observed_auc = grouped_cv_auc(y)

donor_groups = (
    discovery_meta.groupby("donor")["group"]
    .first()
    .str.startswith("High")
    .astype(int)
)
rng = np.random.default_rng(SEED)
null_aucs = []
for _ in range(200):
    shuffled_donor_labels = pd.Series(
        rng.permutation(donor_groups.to_numpy()),
        index=donor_groups.index,
    )
    shuffled_sample_labels = (
        discovery_meta["donor"].map(shuffled_donor_labels).astype(int).to_numpy()
    )
    null_aucs.append(grouped_cv_auc(shuffled_sample_labels))

null_aucs = np.asarray(null_aucs)
permutation_p = (np.sum(null_aucs >= observed_auc) + 1) / (len(null_aucs) + 1)

leave_one_donor_scores = pd.Series(np.nan, index=discovery_meta.index, dtype=float)
for donor in sorted(discovery_meta["donor"].unique()):
    test = discovery_meta["donor"].eq(donor).to_numpy()
    train = ~test
    model = make_pipeline(
        StandardScaler(),
        LogisticRegression(C=0.2, class_weight="balanced", max_iter=10000),
    )
    model.fit(x.iloc[train], y[train])
    leave_one_donor_scores.loc[test] = model.predict_proba(x.iloc[test])[:, 1]

lodo_auc = roc_auc_score(y, leave_one_donor_scores.to_numpy())
summary = pd.DataFrame(
    [
        {
            "features": len(features),
            "grouped_cv_observed_AUC": observed_auc,
            "permutation_iterations": len(null_aucs),
            "permutation_null_mean_AUC": float(null_aucs.mean()),
            "permutation_null_q95_AUC": float(np.quantile(null_aucs, 0.95)),
            "permutation_p": float(permutation_p),
            "leave_one_donor_out_AUC": float(lodo_auc),
        }
    ]
)
summary.to_csv(RESULTS / "robustness_permutation_summary.csv", index=False, encoding="utf-8-sig")
pd.DataFrame({"null_AUC": null_aucs}).to_csv(
    RESULTS / "robustness_permutation_null.csv",
    index=False,
    encoding="utf-8-sig",
)
leave_one_donor_scores.rename("leave_one_donor_out_score").to_frame().assign(
    sample_title=discovery_meta["sample_title"],
    donor=discovery_meta["donor"],
    group=discovery_meta["group"],
).to_csv(
    RESULTS / "robustness_leave_one_donor_out.csv",
    index=False,
    encoding="utf-8-sig",
)
print(summary.to_string(index=False))
