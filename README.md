# TICT-binder-Toolkit

一个用于蛋白质binder设计、筛选和分析的工具包，支持蛋白-蛋白、蛋白-小分子和蛋白-DNA复合物的处理。

## 功能概述

TICT-binder-Toolkit 提供了一套完整的工具链，用于：

1. **筛选阶段**：根据AF3/Boltz2打分筛选高质量的binder
2. **界面分析**：识别界面残基或近邻残基
3. **突变生成**：生成PAPd引入位点的突变序列
4. **YAML生成**：生成Boltz2可识别的输入文件
5. **结果分析**：批量分析亲和力和结构特征

## 工作流程

```
筛选 → 界面分析 → 突变生成 → YAML生成 → 结果分析
```

### 详细流程

1. **筛选阶段**
   - 蛋白-蛋白/蛋白-DNA：使用AlphaFold3的ipTM指标（默认阈值>0.75）
   - 蛋白-小分子：使用Boltz2的binding_probability_binary指标（默认阈值>0.5）

2. **界面残基分析**
   - 蛋白质binder：分析interface残基
   - 小分子binder：分析小分子周围5Å范围内的残基
   - DNA binder：分析DNA分子周围5Å范围内的残基

3. **突变生成**
   - 将界面残基突变为G（Glycine）
   - 生成突变序列文件

4. **YAML生成**
   - 将突变序列转换为Boltz2可识别的YAML输入文件
   - 自动添加PAPd配体约束

5. **结果分析**
   - 批量分析亲和力（affinity_pred_value, binding_probability_binary）
   - 计算SASA（溶剂可及表面积）
   - 计算二面角（dihedral1, dihedral3）
   - 提取置信度分数

## 安装

### 系统要求

- Python >= 3.7
- PyMOL（需要单独安装）

### 安装步骤

1. 克隆仓库：
```bash
git clone https://github.com/yourusername/TICT-binder-Toolkit.git
cd TICT-binder-Toolkit
```

2. 安装Python依赖：
```bash
pip install -r requirements.txt
```

3. 安装PyMOL：
   - **Linux**: `conda install -c conda-forge pymol-open-source`
   - **Windows**: 从 [PyMOL官网](https://pymol.org/) 下载安装
   - **macOS**: `brew install pymol`

## 快速开始

### 1. 筛选Binder

```bash
# 筛选AF3结果（蛋白-蛋白/蛋白-DNA）
python scripts/filter_binders.py --type af3 --input-dir ./af3_results --threshold 0.75

# 筛选Boltz2结果（蛋白-小分子）
python scripts/filter_binders.py --type boltz2 --input-dir ./boltz2_results --threshold 0.5
```

### 2. 分析界面残基

```bash
# 分析蛋白-蛋白界面残基
python scripts/analyze_residues.py --type interface --input-dir ./structures

# 分析小分子binder近邻残基（5Å）
python scripts/analyze_residues.py --type proximity --input-dir ./structures --cutoff 5.0

# 分析DNA binder近邻残基
python scripts/analyze_residues.py --type dna --input-dir ./structures --cutoff 5.0
```

### 3. 生成突变序列

```bash
python scripts/generate_mutations.py --input-csv interface_residues.csv --output-csv mutations.csv
```

### 4. 生成YAML文件

```bash
python scripts/generate_yaml.py --input-csv mutations.csv --template templates/smallmolecule_binder.yaml --output-dir yaml_files
```

### 5. 分析结果

```bash
python scripts/analyze_results.py --input-dir ./boltz2_results --output-csv results.csv
```

## 项目结构

```
TICT-binder-Toolkit/
├── tict_toolkit/          # 核心包
│   ├── filtering/         # 筛选模块
│   ├── analysis/          # 分析模块
│   ├── mutation/          # 突变生成模块
│   ├── yaml_generator/    # YAML生成模块
│   └── utils/             # 工具模块
├── scripts/               # 命令行脚本
├── data/                  # 数据文件
├── templates/             # YAML模板
├── examples/              # 示例和教程
└── tests/                 # 测试文件
```

## 详细文档

- [工作流示例](examples/workflow_example.md)
- [API文档](docs/api.md)（待完善）
- [常见问题](docs/faq.md)（待完善）

## 贡献

欢迎贡献！请查看 [CONTRIBUTING.md](CONTRIBUTING.md) 了解详细信息。

## 许可证

本项目采用 MIT 许可证。详见 [LICENSE](LICENSE) 文件。

## 致谢

- AlphaFold3 团队
- Boltz2 团队
- PyMOL 开发团队

## 联系方式

如有问题或建议，请提交 Issue 或 Pull Request。

