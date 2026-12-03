# 模型金属约束的部分结果

选取 A549__GSM7701357、MCF-7__GSM7701355、K562__GSM7701375 三个已完成的样本特异 ecModel，展示 Fe、Cu、Zn、Mg 四种独立约束，共 12 条既有优化结果。三个完整基线 ecModel 以 MATLAB 数据文件附在 `ecmodels/`。

## 约束与结果

`results/three_models_four_metals_20pct_cap.csv` 从已有 `model_metal_audit.csv` 原样抽取对应 12 行，未在此次上传中重新求解。

- 每次只约束一种金属，其供给上限为同一模型 WT 基线金属通量的 20%。原记录中的 `protein_pool_lb` 为 -148.25。
- `WT_metal_flux`、`metal_cap`：WT 金属通量与限制上限；`wt_biomass`、`pFBA_biomass`：基线与约束后的生物量通量。
- `retention`、`biomass_over_WT`：约束后 / WT 的生物量比值。
- `status`、`pair_ok`、`budget_ok` 保留原审计记录。本次选取的 12 行均为 OPTIMAL，配对与预算闭合检查均通过。
- `WT_residual`、`cap_residual` 为原金属预算闭合残差；其余列沿用原始源表定义，不改写数值。

`coefficients/` 保存每个示例模型的蛋白辅因子计量反应表，包含非金属辅因子类别。它记录蛋白的参考计量关系，不等于全模型金属总通量。

## ecModel 与样本

`sample_manifest.csv` 列出三个 GEO 样本的来源、TPM 原文件校验值、MATLAB 模型变量名与矩阵规模。MAT 文件为模型与既有元数据；保存的是基线模型，不是三份已经施加四种金属限制的模型。限制后的结果见独立 CSV。

三个样本来自 [GSE240542](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE240542)，分别由单样本 TPM 构建 ftINIT，再构建酶约束模型。文件校验值见 `source_checksums.csv`。

## 使用代码

2026-12-03 补充了 [模型构建和金属约束的精简用法](code/README.md)。可直接用 `code/run_metal_constraints.m` 运行一个已上传 ecModel 的 WT 与四种独立金属限制；`code/model_building/` 提供单样本 TPM 到 ftINIT / ecModel 的入口、安装路径模板和一个真实 A549 TPM 示例。

模型结果表示给定模型、注释、培养和优化设定下的计算输出。这里与转录组子项目使用相同细胞系的不同表达样本，不能直接视为样本内对照。
