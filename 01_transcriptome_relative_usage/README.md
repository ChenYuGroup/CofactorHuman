# 转录组计算的金属相对用量

选取本地 CCLE 表达快照中的 A549、MCF7、K-562，展示 Fe、Cu、Zn、Mg，共 12 条结果。

## 数据与计算口径

- `coefficients/sym_id_final_fe_cu_set.csv`：用户提供的原始基因/蛋白金属系数表，保留全部原列。
- `coefficients/gene_metal_coefficients_deduplicated.csv`：实际用于计算的基因系数表，沿用已有数据整理结果。同一规范基因名的多条系数按每种金属取最大值；原始表的 `fe_set`、`cu_set` 对应 `Fe`、`Cu`。
- 表达输入为本地 `CCLE_expression.csv`，原值为 log2(TPM+1)，先还原为 TPM。同一规范基因名对应多个表达列时取最大 TPM，避免重复累加。
- 金属 m 的表达加权分数为所有匹配基因的 TPM × 金属系数之和。没有系数注释的基因不参与求和，不代表其真实金属需求为零。
- `relative_to_A549_same_metal` = 该细胞系的分数 / A549 同一种金属的分数，因此每种金属的 A549 参考值都是 1。此比值用于同一种金属在三个细胞系间比较。
- `weighted_TPM_score` 是系数加权的表达指标，不是实测金属含量、绝对摄取量或代谢通量。这里使用全细胞基因表达，不限定线粒体基因。

本子项目的 12 条结果于 2026-11-26 从现有本地表达快照计算。2026-12-03 补充了精简 Python 代码和三个样本的系数匹配基因表达示例；完整 CCLE 表达矩阵未纳入仓库。

## 运行金属得分代码

在仓库根目录执行以下命令，需要 Python 3.9 或以上，不需要安装额外 Python 包：

```sh
python 01_transcriptome_relative_usage/code/metal_score.py
```

默认使用 `examples/expression_tpm.csv` 与现有基因系数表，计算三个 CCLE 样本的四种金属得分，以 A549 / ACH-000681 同一种金属的分数为参考，结果保存到 `generated/metal_scores.csv`。示例只保留与系数表匹配的 4,077 个规范基因；不包含完整转录组。它从原 CCLE 快照还原线性 TPM，并按已有基因映射去重，可以核对本目录已公布的 12 条分数及相对值。

换成自己的数据：

```sh
python 01_transcriptome_relative_usage/code/metal_score.py --expression my_expression.csv --reference control_1 --metals Fe Cu Zn Mg --scale tpm --out generated/my_scores.csv
```

表达 CSV 的第一列标题必须是 `gene_symbol`，其余列标题为样本 ID，每行是一个基因。系数表使用同一套规范基因名，需含 `gene_symbol` 和所选金属列。`--coefficients` 可指定自己的系数表。代码不自动做 Ensembl / UniProt 到基因名的映射，须预先统一标识。

`--scale log2-tpm1` 用于 log2(TPM+1) 输入；其他变换或 counts/FPKM 不能标为 TPM。表达或系数中的重复基因按每列最大值合并，缺失、负数和无穷值报错。缺少参考样本、无基因匹配或参考金属得分为零时也报错，不输出伪造的相对值。结果的 `relative_to_reference_same_metal` 与历史表的 `relative_to_A549_same_metal` 在默认参考下含义一致。

## 来源

CCLE 样本标识为 A549 / ACH-000681、MCF7 / ACH-000019、K-562 / ACH-000551。表达快照未记录明确的发布版本，不推断版本号。文件的字节校验值见 `source_checksums.csv`。背景来源：[CCLE](https://sites.broadinstitute.org/ccle/)、[DepMap 数据门户](https://depmap.org/portal/data_page/)。

与模型子项目对应的是相同细胞系，表达样本不是同一份：本目录使用 CCLE 样本，模型目录使用 GEO 样本。两个子项目不作为同一样本的配对比较。
