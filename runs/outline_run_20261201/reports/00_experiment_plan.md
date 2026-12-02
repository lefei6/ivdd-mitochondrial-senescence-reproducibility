## Material Passport

- Origin Skill: experiment-agent
- Origin Mode: plan
- Origin Date: 2026-12-01
- Verification Status: UNVERIFIED
- Version Label: code_plan_v1

## Experiment Overview

- **Title**：按原始大纲重跑椎间盘退变线粒体衰老诊断与免疫/单细胞研究
- **Objective**：依据已下载的 bulk、单细胞、HAGR、MitoCarta、LM22、FinnGen 和 eQTLGen 数据，重跑全部可执行模块，并保留所有前置检查结果。
- **Hypothesis**：线粒体衰老相关基因在髓核退变中形成可复现的诊断特征，并在髓核细胞及免疫微环境中具有可定位的表达变化。
- **Type**：analysis

## Setup

- **Language/Framework**：Python 3.12、pandas、SciPy、scikit-learn、pyreadr
- **Entry Command**：分阶段运行 `scripts/` 中的脚本
- **Working Directory**：`C:\Users\于乐飞\Desktop\1130\paper1\runs\outline_run_20261201`
- **Dependencies**：见项目 `vendor/`
- **Environment**：Windows；3.17 GB 原始数据库；16 个逻辑处理器

## Inputs

| Input | Path | Description |
|---|---|---|
| GEO bulk/raw | `data/geo/` | GSE70362、GSE186542、GSE56081、GSE124272、GSE150408、GSE23130、GSE165722 |
| 单细胞原始矩阵 | `data/geo/singlecell/GSE165722/` | 8 个样本的 cell-gene count 表 |
| MitoCarta3.0 | `data/genes/Human.MitoCarta3.0.xls` | 1,136 个人类线粒体基因 |
| CellAge/GenAge | `data/genes/*.bb` | HAGR 衰老基因注释 |
| LM22 | `data/immune/LM22.txt` | 22 类免疫细胞签名 |
| FinnGen R13 | `data/external/finngen/` | `M13_INTERVERTEB` 结局 |
| eQTLGen 衍生库 | `data/external/eqtlgen/` | TWAS 权重与遗传力 |
| 脊柱 MR 辅助包 | `data/external/spinal_mr/` | FinnGen/eQTLGen MR 工具和结果 |

## Analysis Order and Gates

1. 数据审计：组织类型、样本量、分组、平台和文件完整性。
2. 基因集：MitoCarta3.0 ∩ CellAge；若 MSR-DEG<5，扩展为 CellAge ∪ GenAge。
3. 差异分析：GSE70362-NP，`|log2FC|>0.5`、`FDR<0.05`。
4. 功能富集：整体、上调和下调基因分别运行 GO/KEGG/Reactome。
5. 机器学习：LASSO、随机森林、SVM-RFE；内部验证必须按供体分组。
6. 外部验证：GSE186542 为严重程度验证；GSE56081 仅在注释覆盖足够时使用。
7. 免疫浸润：LM22；简化 NNLS 与置换检验只作为探索性方法，不冒称标准 CIBERSORT。
8. 单细胞：GSE165722，M=II–III、S=IV–V；保存 QC、伪 bulk 和不同 NP 定义下的敏感性结果。
9. MR 前置检查：检查 GRCh37 eQTLGen 文件和 Top SNP P；缺少 beta/SE/F 时不执行正式 MR。
10. 结果汇总：所有阴性、失败和替代方案均报告。

## Expected Outputs

| Output | Path | Success Criterion |
|---|---|---|
| 基因集与交集 | `results/` | 文件存在且计数可复算 |
| 差异分析与外部验证 | `results/` | 全基因组、MSR 子集和外部方向均有表 |
| ML 分组嵌套结果 | `results/ML_grouped_nested_performance.csv` | 外层按供体留出 |
| 免疫浸润 | `results/immune_*` | 明确方法边界和多重校正 |
| 单细胞结果 | `results/singlecell_*` | 固定 QC、定义和样本分组 |
| MR 可行性 | `results/eqtlgen_rdat_summary.csv` | 每基因文件、Top SNP P、hsq 齐全 |
| 最终报告 | `reports/` | 结论与证据一致，不隐藏负结果 |

## Monitoring Configuration

- **Timeout**：单脚本 30 分钟；单细胞 60 分钟
- **Monitor files**：`results/`、`logs/`
- **Experiment type override**：analysis

## Primary Metrics

- MSR-DEG 数量与效应方向
- 按供体分组的嵌套交叉验证 AUC
- 外部验证 AUC 与跨数据集方向一致率
- 单细胞 NP/免疫样细胞中的检出率和伪 bulk 差异
- 符合 `TopSNP P<5e-8` 的 MR 候选数量及工具变量完整性

## Success Threshold

- 诊断模型必须在供体分组嵌套验证和独立数据集中保持一致方向。
- 免疫或单细胞结论必须通过相应多重校正，并报告样本量限制。
- 不满足条件时记录为阴性结果，不强行进入论文阳性叙事。
