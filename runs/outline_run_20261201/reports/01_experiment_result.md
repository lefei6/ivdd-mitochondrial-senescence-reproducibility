## Material Passport

- Origin Skill: experiment-agent
- Origin Mode: run
- Origin Date: 2026-12-01
- Verification Status: UNVERIFIED
- Version Label: exp_result_v1

## Experiment Result

- **ID**：outline_run_20261201
- **Type**：analysis
- **Status**：completed
- **Command**：依序运行 `scripts/` 中的基因集、差异、机器学习、外部一致性、免疫浸润和单细胞脚本
- **Working Directory**：`C:\Users\于乐飞\Desktop\1130\paper1\runs\outline_run_20261201`
- **Exit Code**：全部核心脚本均为 0

## 1. 数据前置检查

- GSE70362 髓核 24 例：低分级 8 例、高分级 16 例，来自 18 名供体。
- GSE186542 髓核 6 例：早期 3 例、晚期 3 例。
- GSE56081 髓核 10 例，但平台注释仅恢复 128 个基因，未覆盖任何目标候选基因。
- GSE124272 与 GSE150408 官方记录为外周血，不能作为髓核诊断验证。
- GSE23130 为纤维环，仅可用于跨组织探索；本轮未进入主分析。
- GSE165722 为 8 例髓核单细胞；原始论文定义为 M=II–III、S=IV–V，各 4 例。

## 2. 基因集与差异分析

| 基因集 | 数量 |
|---|---:|
| MitoCarta3.0 | 1,136 |
| CellAge | 865 |
| MitoCarta3.0 ∩ CellAge | 48 |
| CellAge ∪ GenAge | 1,056 |
| MitoCarta3.0 ∩ HAGR | 68 |
| GSE70362 可测扩展候选 | 64 |
| GSE186542 可测扩展候选 | 66 |

GSE70362 共得到 443 个 DEG。MSR-DEG 只有 SOD2：

- log2FC=0.577
- P=0.0372
- FDR=0.0407

GSE186542 中同样只有 1 个候选达到相同阈值，但 SOD2 方向相反（log2FC=-1.152，FDR=0.0816，未达到 FDR 阈值）。

## 3. 机器学习

普通三算法交集得到 6 个基因：ARG2、DHRS2、NBR1、PYCR1、SOD2、UCP3。

| 评估 | AUC |
|---|---:|
| 发现集表观 AUC | 0.969 |
| 非分组重复交叉验证 | 0.903 |
| GSE186542 外部 AUC | 0.111 |
| 供体分组嵌套交叉验证 | 0.623 |
| 分组嵌套模型外部 AUC | 0.444 |

供体分组嵌套后，14 个候选的筛选频率以 ARG2（100/100）、APEX1（92/100）、PYCR1（67/100）最高，但整体模型不稳定。

## 4. 跨数据集一致性

62 个共同可测候选基因中：

- 方向一致 32 个，方向相反 30 个。
- 一致率 51.6%。
- Spearman ρ=0.077，P=0.550。
- 方向符号检验 P=0.899。

发现集与外部队列之间没有表达方向一致性。SOD2 在发现集升高、外部降低；单基因 AUC 分别为 0.773 和 0.000。

## 5. 功能富集

- 443 个 DEG 整体：GO、KEGG、Reactome 均无显著条目。
- 上调基因：前列腺素代谢、细胞外基质组装、凋亡和胶原纤维组织相关 GO；Reactome 前列腺素/血栓素合成显著。
- 下调基因：金属硫蛋白结合金属、金属离子响应相关 Reactome 条目。
- KEGG 无显著条目。

## 6. 免疫浸润

LM22 与 GSE70362 共有 513 个签名基因。由于标准 CIBERSORT 软件未在当前环境运行，本轮采用非负最小二乘探索，不等同于 CIBERSORT。

- Tfh 在退变组较低，参数检验 P=0.0054，置换 P=0.0071，FDR=0.131。
- 静息肥大细胞较低，置换 P=0.0119，FDR=0.131。
- M1 巨噬细胞较高，未校正 P=0.0538，置换 P=0.0712。
- 所有细胞类型经 BH 校正后均不显著。

## 7. 单细胞

按原论文 QC 阈值（基因数≥600，线粒体比例<8%）：

- 质控后 16,443 个细胞。
- M 组 7,802 个，S 组 8,641 个。

不同 NP 定义下，SOD2 的 M/S 差异均不显著：

| 定义 | M 平均表达 | S 平均表达 | P |
|---|---:|---:|---:|
| ACAN 阳性 | 1.560 | 1.602 | 0.878 |
| SOX9 阳性 | 1.428 | 1.672 | 0.417 |
| NP-like | 1.578 | 1.663 | 0.769 |
| NP-strict | 1.343 | 1.605 | 0.376 |
| 免疫样 | 2.710 | 3.163 | 0.060 |

连续分级趋势和细胞比例分析经多重校正后均无显著结果。当前单细胞数据只适合描述性假设生成。

## 8. MR 前置检查

14 个最终候选中，13 个存在 eQTLGen GRCh37 模型，DHRS2 缺失。

9 个基因的 Top SNP P<5×10⁻⁸：ACLY、ADCK5、APEX1、BCL2L1、FXN、NBR1、NUDT5、POLG、SOD2。

SOD2：

- GRCh37 ID：ENSG00000112096
- 当前 ID：ENSG00000291237
- 模型 SNP：1,069
- hsq=0.237
- N=31,086

RDat 不提供正式 MR 所需的每个 SNP 的 eQTL beta、SE、等位基因、LD 和 F 值，因此正式 MR 未执行。

## 9. 主要结论

1. 原大纲的髓核主数据配置与 GEO 实际组织类型冲突，训练集与验证集定义必须修正。
2. 只有 SOD2 达到 MSR-DEG 主阈值，无法形成多基因诊断集。
3. 表观高 AUC 主要由特征选择泄漏和供体重复造成；供体分组嵌套验证仅 0.623，外部 AUC 为 0.444。
4. 跨数据集表达方向没有一致性。
5. 免疫浸润、通路和单细胞结果均未形成稳定、经校正的多基因证据。
6. 当前不应继续按“阳性多基因诊断模型”撰写论文；更合理的定位是诊断特征无法复现的方法学研究，或补充新的高质量髓核数据。

## 10. 未执行或降级模块

- GSE56081 完整外部验证：平台注释只覆盖 128 个基因，目标基因为 0。
- GSE124272/GSE150408 髓核验证：实际为外周血，取消主验证资格。
- GSE23130 跨组织验证：未进入主分析，避免将纤维环结果与髓核混合。
- 标准 CIBERSORT：软件未执行，使用 NNLS 替代并明确标注。
- 正式 MR：缺少原始 eQTLGen SNP 级汇总统计。

## 11. 输出文件

运行目录 `results/` 共生成 59 个结果文件，包括：

- `gene_set_summary.csv`
- `GSE70362_NP_all_DEGs.csv`
- `MSR_genes_discovery_stats.csv`
- `ML_feature_selection.csv`
- `ML_model_performance.csv`
- `ML_grouped_nested_performance.csv`
- `cross_dataset_consistency_summary.csv`
- `enrichment_summary.csv`
- `immune_NNLS_group_tests.csv`
- `immune_permutation_tests.csv`
- `singlecell_sample_qc_summary.csv`
- `singlecell_sensitivity_sample_tests.csv`
- `eqtlgen_rdat_summary.csv`
