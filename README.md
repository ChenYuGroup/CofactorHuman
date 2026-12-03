# CofactorHuman

金属辅因子研究的少量数据、结果与精简使用代码，分为两个子项目。

| 子项目 | 本次内容 |
| --- | --- |
| [转录组计算的金属相对用量](01_transcriptome_relative_usage/) | 金属系数表；A549、MCF7、K-562 的 Fe、Cu、Zn、Mg 表达加权相对用量，共 12 条结果 |
| [模型金属约束](02_metal_constrained_models/) | 三个样本、四种金属上限为 WT 的 20% 时的既有优化结果，共 12 条；三个基线 ecModel 的 MAT 数据文件及其蛋白辅因子系数表 |

各子项目的 README 说明计算口径、样本来源和字段含义。转录组指标与模型通量含义不同；两个子项目使用相同细胞系的不同表达样本。

## 代码使用入口

2026-12-03 补充三部分必要代码，保留小示例，不上传完整研究目录：

| 用途 | 入口 | 使用说明 |
| --- | --- | --- |
| 金属得分 | [metal_score.py](01_transcriptome_relative_usage/code/metal_score.py) | [输入格式与 Python 命令](01_transcriptome_relative_usage/README.md#运行金属得分代码) |
| 模型构建 | [run_tumor_ecmodels.m](02_metal_constrained_models/code/model_building/run_tumor_ecmodels.m) | [单样本 TPM 到 ecModel](02_metal_constrained_models/code/README.md#2-从单样本-tpm-构建-ecmodel) |
| 金属约束 | [run_metal_constraints.m](02_metal_constrained_models/code/run_metal_constraints.m) | [直接运行已上传的 ecModel](02_metal_constrained_models/code/README.md#1-给已有-ecmodel-加金属约束) |

在仓库根目录运行 `python 01_transcriptome_relative_usage/code/metal_score.py` 即可计算示例金属得分，不需要额外 Python 包。模型相关步骤需要已安装的 MATLAB、相应工具箱和 Gurobi；完整建模另需 GECKO / DLKcat 环境。模型构建默认仅处理一个 A549 样本。运行生成的文件位于 `generated/`，本机安装路径配置和参考缓存不提交到 Git。

本次核对：Python 示例复算与已公布的 12 条金属得分和相对值一致，输入异常检查通过；五个 MATLAB 文件通过 R2023a 代码分析器的语法检查。此次未重新运行 MATLAB 优化与 DLKcat 建模：验证环境中的 MATLAB 在启动阶段发生访问冲突，未执行到脚本。因此 MATLAB 运行结果以各工具箱和求解器配置好的环境中实际运行及状态日志为准。

结果初次整理日期为 2026-11-26，代码补充日期为 2026-12-03。`upload_manifest.csv` 给出 Git 中保存的文件大小和 SHA256，便于核对；TSV 保留原始字节以匹配建模输入校验，其余文本以 Git 保存的 LF 换行为准。源文件的原始字节校验值见各子项目的 `source_checksums.csv`。
