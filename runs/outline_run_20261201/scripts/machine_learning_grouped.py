from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.feature_selection import RFECV
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold
from sklearn.preprocessing import StandardScaler
from sklearn.svm import LinearSVC


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
SEED = 20261201


def select_features(x_train: np.ndarray, y_train: np.ndarray, genes: list[str]) -> list[str]:
    lasso = LogisticRegression(
        l1_ratio=1.0,
        solver="liblinear",
        C=0.1,
        class_weight="balanced",
        max_iter=20000,
    )
    lasso.fit(x_train, y_train)
    lasso_genes = (
        pd.Series(np.abs(lasso.coef_[0]), index=genes).sort_values(ascending=False).head(10).index.tolist()
    )

    forest = RandomForestClassifier(
        n_estimators=500,
        max_depth=3,
        min_samples_leaf=3,
        class_weight="balanced",
        random_state=SEED,
        n_jobs=1,
    )
    forest.fit(x_train, y_train)
    forest_genes = (
        pd.Series(forest.feature_importances_, index=genes)
        .sort_values(ascending=False)
        .head(10)
        .index.tolist()
    )

    svm = LinearSVC(C=0.1, class_weight="balanced", max_iter=20000, random_state=SEED)
    rfecv = RFECV(
        svm,
        min_features_to_select=5,
        step=2,
        cv=StratifiedKFold(n_splits=3, shuffle=True, random_state=SEED),
        scoring="roc_auc",
    )
    rfecv.fit(x_train, y_train)
    svm_genes = np.asarray(genes)[rfecv.support_].tolist()

    votes = Counter(lasso_genes + forest_genes + svm_genes)
    consensus = [gene for gene, count in votes.items() if count >= 2]
    return sorted(consensus or lasso_genes[:5])


metadata = pd.read_csv(RESULTS / "bulk_sample_metadata.csv")
discovery = pd.read_csv(RESULTS / "GSE70362_NP_expression_log2.csv.gz", index_col=0)
validation = pd.read_csv(RESULTS / "GSE186542_expression_log2CPM.csv.gz", index_col=0)

meta_discovery = metadata.loc[metadata["dataset"].eq("GSE70362-NP")].copy()
meta_validation = metadata.loc[metadata["dataset"].eq("GSE186542")].copy()
meta_validation["count_column"] = [
    "NP_control_1_count",
    "NP_control_2_count",
    "NP_control_3_count",
    "NP_degenerated_1_count",
    "NP_degenerated_2_count",
    "NP_degenerated_3_count",
]

msr = pd.read_csv(RESULTS / "mitocarta_hagr_overlap.csv")["gene"].astype(str)
common = msr.loc[msr.isin(discovery.index) & msr.isin(validation.index)].tolist()

x_discovery = discovery.loc[common, meta_discovery["gsm"]].T.astype(float)
y_discovery = meta_discovery["group"].str.startswith("High").astype(int).to_numpy()
groups = meta_discovery["donor"].astype(str).to_numpy()
x_validation = validation.loc[common, meta_validation["count_column"]].T.astype(float)
y_validation = meta_validation["group"].str.startswith("High").astype(int).to_numpy()

outer_aucs = []
outer_features = []
for repeat in range(20):
    splitter = StratifiedGroupKFold(
        n_splits=5,
        shuffle=True,
        random_state=SEED + repeat,
    )
    for train_index, test_index in splitter.split(x_discovery, y_discovery, groups):
        scaler = StandardScaler()
        x_train = scaler.fit_transform(x_discovery.iloc[train_index])
        x_test = scaler.transform(x_discovery.iloc[test_index])
        selected = select_features(x_train, y_discovery[train_index], common)
        classifier = LogisticRegression(C=0.2, class_weight="balanced", max_iter=10000)
        classifier.fit(x_train[:, [common.index(gene) for gene in selected]], y_discovery[train_index])
        score = classifier.predict_proba(
            x_test[:, [common.index(gene) for gene in selected]]
        )[:, 1]
        outer_aucs.append(roc_auc_score(y_discovery[test_index], score))
        outer_features.extend(selected)

frequencies = pd.Series(Counter(outer_features), name="selection_count").sort_values(ascending=False)
frequencies.index.name = "gene"
frequencies.to_csv(RESULTS / "ML_grouped_selection_frequency.csv", encoding="utf-8-sig")

final_scaler = StandardScaler()
x_discovery_scaled = final_scaler.fit_transform(x_discovery)
final_features = select_features(x_discovery_scaled, y_discovery, common)
final_columns = [common.index(gene) for gene in final_features]

final_model = LogisticRegression(C=0.2, class_weight="balanced", max_iter=10000)
final_model.fit(x_discovery_scaled[:, final_columns], y_discovery)

validation_mean = x_validation.mean(axis=0)
validation_sd = x_validation.std(axis=0, ddof=0).replace(0, 1)
x_validation_z = ((x_validation - validation_mean) / validation_sd).loc[:, final_features]
external_score = final_model.predict_proba(x_validation_z)[:, 1]
external_auc = roc_auc_score(y_validation, external_score)

summary = pd.DataFrame(
    [
        {
            "method": "donor-grouped nested repeated 5-fold",
            "repeats": 20,
            "n_folds": len(outer_aucs),
            "auc_mean": float(np.mean(outer_aucs)),
            "auc_ci_low": float(np.quantile(outer_aucs, 0.025)),
            "auc_ci_high": float(np.quantile(outer_aucs, 0.975)),
            "external_AUC": external_auc,
            "final_features": ",".join(final_features),
        }
    ]
)
summary.to_csv(RESULTS / "ML_grouped_nested_performance.csv", index=False, encoding="utf-8-sig")
print(summary.to_string(index=False))
print("\n筛选稳定度：")
print(frequencies.head(20).to_string())
