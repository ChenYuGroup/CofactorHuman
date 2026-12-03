# 模型构建与金属约束：精简用法

下面的命令均从仓库根目录运行。金属约束可以直接使用已经上传的三个 ecModel，不必先重新建模。

## 1. 给已有 ecModel 加金属约束

环境：MATLAB、[COBRA Toolbox](https://github.com/opencobra/cobratoolbox)、[RAVEN](https://github.com/SysBioChalmers/RAVEN) 与可用的 Gurobi MATLAB 接口及许可。参考版本为 MATLAB R2023a、RAVEN 2.9.3.0、Gurobi 11.0.0。

先把自己安装的工具箱加入 MATLAB 路径，再运行：

```matlab
addpath('02_metal_constrained_models/code');
summary = run_metal_constraints();
```

默认读取仓库中的 A549 MAT 模型、对应的蛋白辅因子系数表和 `medium.csv`，输出到 `generated/metal_constraints/`。模型输入先按原流程经过 RAVEN YAML 导出/导入，再加入金属层。`medium.csv` 是原计算培养基的 44 个代谢物及摄取下界，逐代谢物映射交换反应，避免把培养基顺序当作模型反应顺序。

换成自己的模型或将金属上限改为 WT 的 50%：

```matlab
summary = run_metal_constraints('my_ecmodel.mat', ...
    'my_model_cofactor_coefficients.csv', 'my_medium.csv', ...
    'generated/my_model', 0.50);
```

- MAT 文件须包含 `ecModel` 变量，也支持 `.yml` / `.yaml`。输入应为尚未添加金属层的 Human-GEM 衍生 ecModel。
- 系数 CSV 使用已上传示例的结构，至少有 `reaction`、`ec_rxn_name`、`cofactor_rxn_name` 三列；必须与输入模型中的蛋白供给反应匹配。不要把基因表达得分的系数表直接传进来。
- 先用 WT 最大化生物量，再在最优生物量的数值容差内最小化总绝对通量。Fe、Cu、Zn、Mg 各自独立约束到同一份 WT 通量的指定比例，不是连续叠加四个约束。
- 蛋白池交换下界沿用 -148.25。Fe 将 FE、FE2、SF4、HEM、F3S、FS2、HEA、HEB、HEC 按铁原子数折算；Cu 沿用原流程 CU、CU1、IC4、V79 的计量口径。
- 原研究流程还将 `MAR04942_REV` 中 P41440 的非零计量项置零。本示例明确保留这一模型专用调整，它不是通用于其他模型的生物学规则。
- 输出包括 WT 与四个限制状态的生物量、金属上限、求解状态及全部反应通量。失败状态不写成零；查看 `status`，只有 `OPTIMAL` 才用于比较。

数值结果可能随求解器、替代最优解和参考模型版本变化。历史结果仍保留在 `../results/`，运行代码的输出单独写入 `generated/`。

## 2. 从单样本 TPM 构建 ecModel

额外需要 MATLAB Parallel Computing Toolbox、[Human-GEM](https://github.com/SysBioChalmers/Human-GEM)、[GECKO 3.2.1](https://github.com/SysBioChalmers/GECKO/tree/v3.2.1) 以及 GECKO `runDLKcat` 所使用的 Docker Linux 环境。按 GECKO 对应版本的说明配置 DLKcat 镜像与依赖。

1. 将 `model_building/config.example.json` 复制为同目录的 `config.local.json`，填入自己的五个工具箱安装目录。该本机配置被 Git 忽略。
2. 在 MATLAB 中执行：

```matlab
addpath('02_metal_constrained_models/code/model_building');
cfg = ecmodel_config();
prepare_references(cfg);        % 仅首次：准备 Human-GEM 与 ComplexPortal 参考输入
cfg.stage = 'preflight';
run_tumor_ecmodels(cfg);         % 检查样本与参考输入，不构建模型
cfg.stage = 'all';
run_tumor_ecmodels(cfg);         % 一个 A549 样本：ftINIT -> GECKO / DLKcat
```

首次准备 Human-GEM 参考可能需要数小时。参考输入写入 `local_inputs/`，建模输出写入 `generated/model_building/`，均不提交到 Git。也可以在本机配置中设置 `prepFile`、`complexFile`、`referenceDataRoot`，使用自己已核验的参考输入与 GECKO 注释缓存。`prepData.mat` 须含以 Ensembl ID 为基因标识的 `prepData.refModel`，`complexInfo.mat` 须含 `complexInfo`。

默认只处理随附的 A549 / GSM7701357。使用自己的数据时，在 `dataRoot` 中放置 `sample_manifest.csv`（列为 `cell_line,sample_id,file,sha256`）及每份完整单样本 TSV（列为 `gene_id`、`TPM`）。`file` 为相对 `dataRoot` 的路径，`sha256` 为 TSV 原始字节的 SHA256；保留 TSV 原换行。使用未取对数的非负 TPM；不混用 counts、FPKM 和 log2(TPM+1)。若有多个样本，配置 `sampleIndices`，空数组表示全部样本。

`threshold=1`、ftINIT 步骤 `1+0` 与 `adapter_parameters.json` 沿用原流程。sigma、Ptot、f、gR_exp 是模型设定，不是从 TPM 测得的样本参数。每个样本单独建模，不先平均表达。ftINIT XML 是常规模型；GECKO 的 MAT/YML/XLSX 是酶约束模型。以 `run_summary.csv` 的 `complete` 及错误日志判断完成，不能仅看 MATLAB 是否结束。

建模代码不自动添加培养基或金属层，也不生成新模型的蛋白金属系数表。三个已上传模型已经附有相应系数表，可直接进入第 1 节。更换模型时必须准备与该模型匹配的蛋白辅因子表。

## 代码来源与复现范围

`run_tumor_ecmodels.m` 和 `SampleCofactorHumanAdapter.m` 沿用已完成建模的本地单样本流程；`run_metal_constraints.m` 从已有第二批模型金属约束程序中提取，保留两步 pFBA 和特定模型调整，去掉整队列与绘图功能。这里只提供必要的入口和设置，不打包工具箱、数据库缓存或完整研究脚本。

此次整理验证的范围见仓库根目录 README。重建参考数据会使用工具箱当时可获得的数据库内容，因此不保证逐字节重建历史 ecModel。
