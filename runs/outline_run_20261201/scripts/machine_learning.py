from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.feature_selection import RFECV
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import (
    GridSearchCV,
    RepeatedStratifiedKFold,
    StratifiedKFold,
)
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import LinearSVC


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
SEED = 20261130


def bootstrap_auc(y_true: np.ndarray, score: np.ndarray, repeats: int = 2000) -> tuple[float, float]:
    rng = np.random.default_rng(SEED)
    values = []
    for _ in range(repeats):
        indices = rng.integers(0, len(y_true), len(y_true))
        if np.unique(y_true[indices]).size < 2:
            continue
        values.append(roc_auc_score(y_true[indices], score[indices]))
    return tuple(np.quantile(values, [0.025, 0.975]))


metadata = pd.read_csv(RESULTS / "bulk_sample_metadata.csv")
discovery = pd.read_csv(RESULTS / "GSE70362_NP_expression_log2.csv.gz", index_col=0)
validation = pd.read_csv(RESULTS / "GSE186542_expression_log2CPM.csv.gz", index_col=0)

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

msr = pd.read_csv(RESULTS / "mitocarta_hagr_overlap.csv")["gene"].astype(str)
common = msr.loc[msr.isin(discovery.index) & msr.isin(validation.index)].tolist()

x_discovery = discovery.loc[common, meta_discovery.index].T.astype(float)
y_discovery = meta_discovery["group"].str.startswith("High").astype(int).to_numpy()
x_validation = validation.loc[common, meta_validation.index].T.astype(float)
y_validation = meta_validation["group"].str.startswith("High").astype(int).to_numpy()

scaler = StandardScaler()
x_discovery_scaled = scaler.fit_transform(x_discovery)
x_validation_scaled = (x_validation - x_validation.mean(axis=0)) / x_validation.std(
    axis=0, ddof=0
)

# LASSO: select the ten largest absolute non-zero coefficients.
lasso = LogisticRegression(
    l1_ratio=1.0,
    solver="liblinear",
    class_weight="balanced",
    max_iter=20000,
)
cv5 = RepeatedStratifiedKFold(n_splits=5, n_repeats=2, random_state=SEED)
lasso_search = GridSearchCV(
    lasso,
    {"C": [0.01, 0.03, 0.1, 0.3, 1.0]},
    scoring="roc_auc",
    cv=StratifiedKFold(n_splits=5, shuffle=True, random_state=SEED),
    refit=True,
)
lasso_search.fit(x_discovery_scaled, y_discovery)
lasso = lasso_search.best_estimator_
lasso_ranking = pd.Series(np.abs(lasso.coef_[0]), index=common).sort_values(ascending=False)
lasso_genes = lasso_ranking.head(10).index.tolist()

# Random forest: rank by impurity importance.
forest = RandomForestClassifier(
    n_estimators=1000,
    max_depth=3,
    min_samples_leaf=3,
    class_weight="balanced",
    random_state=SEED,
    n_jobs=1,
)
forest.fit(x_discovery_scaled, y_discovery)
forest_ranking = pd.Series(forest.feature_importances_, index=common).sort_values(ascending=False)
forest_genes = forest_ranking.head(10).index.tolist()

# SVM-RFE: choose its own optimum number of features by five-fold ROC AUC.
svm = LinearSVC(C=0.1, class_weight="balanced", max_iter=20000, random_state=SEED)
rfecv = RFECV(
    svm,
    min_features_to_select=5,
    step=2,
    cv=StratifiedKFold(n_splits=5, shuffle=True, random_state=SEED),
    scoring="roc_auc",
)
rfecv.fit(x_discovery_scaled, y_discovery)
svm_genes = np.asarray(common)[rfecv.support_].tolist()

votes = pd.DataFrame(index=common)
votes["lasso_top10"] = votes.index.isin(lasso_genes)
votes["random_forest_top10"] = votes.index.isin(forest_genes)
votes["svm_rfe"] = votes.index.isin(svm_genes)
votes["votes"] = votes[["lasso_top10", "random_forest_top10", "svm_rfe"]].sum(axis=1)
votes = votes.reset_index(names="gene")

intersection = votes.loc[votes["votes"].eq(3), "gene"].tolist()
consensus = (
    intersection
    if intersection
    else votes.loc[votes["votes"].ge(2), "gene"].sort_values().tolist()
)
if not consensus:
    consensus = list(dict.fromkeys(lasso_genes[:5] + forest_genes[:5]))

votes["selected_consensus"] = votes["gene"].isin(consensus)
votes.sort_values(["votes", "gene"], ascending=[False, True]).to_csv(
    RESULTS / "ML_feature_selection.csv", index=False, encoding="utf-8-sig"
)

model_columns = [gene for gene in common if gene in consensus]
model_discovery = discovery.loc[model_columns, meta_discovery.index].T.astype(float)
model_validation = validation.loc[model_columns, meta_validation.index].T.astype(float)

classifier = make_pipeline(
    StandardScaler(),
    LogisticRegression(C=0.2, class_weight="balanced", max_iter=10000),
)
classifier.fit(model_discovery, y_discovery)
apparent_score = classifier.predict_proba(model_discovery)[:, 1]
apparent_auc = roc_auc_score(y_discovery, apparent_score)
apparent_ci = bootstrap_auc(y_discovery, apparent_score)

repeated_cv = RepeatedStratifiedKFold(n_splits=5, n_repeats=20, random_state=SEED)
cv_aucs = []
for train_index, test_index in repeated_cv.split(model_discovery, y_discovery):
    fold_model = make_pipeline(
        StandardScaler(),
        LogisticRegression(C=0.2, class_weight="balanced", max_iter=10000),
    )
    fold_model.fit(model_discovery.iloc[train_index], y_discovery[train_index])
    fold_score = fold_model.predict_proba(model_discovery.iloc[test_index])[:, 1]
    cv_aucs.append(roc_auc_score(y_discovery[test_index], fold_score))
cv_auc = float(np.mean(cv_aucs))
cv_ci = tuple(np.quantile(cv_aucs, [0.025, 0.975]))

external_raw_score = classifier.predict_proba(model_validation)[:, 1]
external_raw_auc = roc_auc_score(y_validation, external_raw_score)

discovery_mean = model_discovery.mean(axis=0)
discovery_sd = model_discovery.std(axis=0, ddof=0).replace(0, 1)
validation_mean = model_validation.mean(axis=0)
validation_sd = model_validation.std(axis=0, ddof=0).replace(0, 1)
z_classifier = make_pipeline(
    LogisticRegression(C=0.2, class_weight="balanced", max_iter=10000)
)
z_classifier.fit((model_discovery - discovery_mean) / discovery_sd, y_discovery)
external_z_score = z_classifier.predict_proba(
    (model_validation - validation_mean) / validation_sd
)[:, 1]
external_z_auc = roc_auc_score(y_validation, external_z_score)
external_z_ci = bootstrap_auc(y_validation, external_z_score)

sod2_rows = []
if "SOD2" in common:
    sod2_discovery = x_discovery["SOD2"].to_numpy()
    sod2_validation = x_validation["SOD2"].to_numpy()
    sod2_rows.append(
        {
            "model": "SOD2 single gene",
            "discovery_AUC": roc_auc_score(y_discovery, sod2_discovery),
            "validation_AUC": roc_auc_score(y_validation, sod2_validation),
        }
    )

performance = pd.DataFrame(
    [
        {
            "model": "exploratory consensus logistic model",
            "n_features": len(model_columns),
            "discovery_apparent_AUC": apparent_auc,
            "discovery_apparent_CI_low": apparent_ci[0],
            "discovery_apparent_CI_high": apparent_ci[1],
            "discovery_repeated_CV_AUC": cv_auc,
            "discovery_repeated_CV_AUC_low": cv_ci[0],
            "discovery_repeated_CV_AUC_high": cv_ci[1],
            "validation_AUC_raw_scaling": external_raw_auc,
            "validation_AUC_within_dataset_z": external_z_auc,
            "validation_CI_low": external_z_ci[0],
            "validation_CI_high": external_z_ci[1],
        },
        *[
            {
                "model": row["model"],
                "n_features": 1,
                "discovery_apparent_AUC": row["discovery_AUC"],
                "validation_AUC_within_dataset_z": row["validation_AUC"],
            }
            for row in sod2_rows
        ],
    ]
)
performance.to_csv(RESULTS / "ML_model_performance.csv", index=False, encoding="utf-8-sig")

prediction_frame = meta_discovery.loc[:, ["sample_title", "group"]].copy()
prediction_frame["dataset"] = "GSE70362-NP"
prediction_frame["score"] = apparent_score
validation_frame = meta_validation.loc[:, ["sample_title", "group"]].copy()
validation_frame["dataset"] = "GSE186542"
validation_frame["score"] = external_z_score
pd.concat([prediction_frame, validation_frame]).to_csv(
    RESULTS / "ML_sample_scores.csv", index=False, encoding="utf-8-sig"
)

summary = {
    "common_features": len(common),
    "lasso_C": lasso.C,
    "lasso_top10": lasso_genes,
    "random_forest_top10": forest_genes,
    "svm_rfe": svm_genes,
    "three_algorithm_intersection": intersection,
    "consensus_used": model_columns,
}
pd.Series({key: str(value) for key, value in summary.items()}).to_csv(
    RESULTS / "ML_summary.txt", sep="\t", header=False
)
print(performance.to_string(index=False))
print("\n三算法交集：", intersection)
print("共识特征：", model_columns)
