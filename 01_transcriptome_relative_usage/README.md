# 转录组计算的金属相对用量

选取本地 CCLE 表达快照中的 A549、MCF7、K-562，展示 Fe、Cu、Zn、Mg，共 12 条结果。

## 数据与计算口径

- `coefficients/sym_id_final_fe_cu_set.csv`：用户提供的原始基因/蛋白金属系数表，保留全部原列。
- `coefficients/gene_metal_coefficients_deduplicated.csv`：实际用于计算的基因系数表，沿用已有数据整理结果。同一规范基因名的多条系数按每种金属取最大值；原始表的 `fe_set`、`cu_set` 对应 `Fe`、`Cu`。
- 表达输入为本地 `CCLE_expression.csv`，原值为 log2(TPM+1)，先还原为 TPM。同一规范基因名对应多个表达列时取最大 TPM，避免重复累加。
- 金属 m 的表达加权分数为所有匹配基因的 TPM × 金属系数之和。没有系数注释的基因不参与求和，不代表其真实金属需求为零。
- `relative_to_A549_same_metal` = 该细胞系的分数 / A549 同一种金属的分数，因此每种金属的 A549 参考值都是 1。此比值用于同一种金属在三个细胞系间比较。
- `weighted_TPM_score` 是系数加权的表达指标，不是实测金属含量、绝对摄取量或代谢通量。这里使用全细胞基因表达，不限定线粒体基因。

本子项目的 12 条结果于 2026-11-26 从现有本地表达快照计算，仅上传小型结果和系数表。完整表达矩阵与分析代码未纳入本次提交。

## 来源

CCLE 样本标识为 A549 / ACH-000681、MCF7 / ACH-000019、K-562 / ACH-000551。表达快照未记录明确的发布版本，不推断版本号。文件的字节校验值见 `source_checksums.csv`。背景来源：[CCLE](https://sites.broadinstitute.org/ccle/)、[DepMap 数据门户](https://depmap.org/portal/data_page/)。

与模型子项目对应的是相同细胞系，表达样本不是同一份：本目录使用 CCLE 样本，模型目录使用 GEO 样本。两个子项目不作为同一样本的配对比较。
