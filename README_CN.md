# TICT-binder-Toolkit

[English](README.md) | **中文**

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue.svg)](https://www.python.org/)

用于 **PAPD 非天然氨基酸（UAA）位点筛选**、**AlphaFold 3 结构打分** 以及 **TICT_GNN 主动学习筛选** 的模块化工具包。

---

## 概述

本仓库包含两个互补的工作流：

1. **PAPD 位点筛选与 AlphaFold 3 打分（`tict_toolkit/`、`scripts/`）**
   - 在 Binder 链上选出可引入 PAPD 的候选位点：蛋白–蛋白界面残基（`dASA > 1.0`），或距靶标/配体链 `5 Å` 以内的近邻残基。
   - 将每个位点突变成甘氨酸，生成两套 AlphaFold 3.0.1 输入（`complex` 复合物与 `monomer` 单体），使用 `templates/template_PAPdscan.json` 中的 `PAPDGLY`（`C13` 共价连接至甘氨酸 `CA`）。
   - 用六个结构指标的 sigmoid 等权平均对复合物/单体预测结果排序，挑选得分最高的位点。
2. **TICT_GNN 主动学习筛选（`tict_gnn/`）**
   - 基于 Boltz2 或 AlphaFold 3 的 single / pair embedding 构建稀疏有向图（序列近邻 `i±1, i±2` + pair L2 范数 top-8 远程近邻）。
   - 训练 5 折边条件注意力图神经网络（GNN），输出候选变体的集成均值与标准差排序。
   - 详情见 [tict_gnn/README.md](tict_gnn/README.md) 和 [tict_gnn/docs/algorithm.md](tict_gnn/docs/algorithm.md)。

---

## 目录结构

```text
TICT-binder-Toolkit/
├── tict_toolkit/              # PAPD 位点筛选、突变、模板与打分核心包
├── scripts/                   # PAPD 位点工作流命令行入口
├── templates/                 # AlphaFold 3 (template_PAPdscan.json) 与 Boltz2 (papd_covalent.yaml) 模板
├── data/                      # 配体说明 (LIGAND.md) 与 Boltz2 可选文件 (PAPDL.pkl)
├── examples/
│   ├── input/                 # 论文示例复合物（6M3M NTD + 设计的 Binder）
│   └── scoring/               # 最小示例打分输入表与预期输出表
├── tict_gnn/                 # 合并后的 TICT_GNN 主动学习模块（MIT；主动学习模块，见 tict_gnn/NOTICE.md）
├── tests/                     # 单元测试与契约测试
├── environment.yml            # PAPD 位点工作流 conda 环境（含 PyMOL 与 RDKit）
├── environment.tict_gnn.yml  # TICT_GNN 独立 conda 环境（含 PyTorch）
├── pyproject.toml             # PEP 621 打包配置
├── CITATION.cff               # 软件引用元数据（预印本上线后补充）
└── LICENSE                    # MIT 许可证
```

> 旧版 v1 脚本与历史整理笔记已从默认分支移除，仍可在 Git 历史 tag `v1.0.0`、`v2.0.0` 中查阅。

---

## 安装

### 1. PAPD 位点工作流（CPU + PyMOL）

```bash
bash install_papd.sh
conda activate papd-sites
pip install -e .
```

如果只需要 Python 打分/解析模块（无需 PyMOL 几何选点）：

```bash
pip install -r requirements.txt
pip install -e .
```

> AlphaFold 3.0.1 不在本环境中，需外部运行预测后将结果目录传入打分脚本。

### 2. TICT_GNN 主动学习模块（可选，PyTorch / GPU）

为避免把 PyTorch/CUDA 依赖引入纯 CPU 的 PAPD 位点工具，建议为 `tict_gnn/` 使用独立环境：

```bash
conda env create -f environment.tict_gnn.yml
conda activate tict_gnn
pip install -e tict_gnn/
```

GPU 训练请安装与本机 CUDA 版本匹配的 PyTorch。详细说明见 [tict_gnn/README.md](tict_gnn/README.md)。

---

## 快速开始：PAPD 位点流程

### 一条命令

准备复合物 CIF 和扁平的 `key: value` 链角色文件（见 [examples/input/chains.yaml](examples/input/chains.yaml)）：

- `structure_id`：结构 ID（对应 CIF 文件名去掉 `.cif`）。
- `binder_chain`：要引入 PAPD 的 Binder 链号。
- `partner_chains`：靶标链号（空格或逗号分隔）。
- `site_rule`：`interface`（蛋白界面 `dASA`）或 `proximity`（距离阈值 Å）。
- `cutoff`：阈值（`interface` 常用 `1.0`，`proximity` 常用 `5.0`）。

> 注意：`chains.yaml` 由 `tict_toolkit/pipeline.py:load_chains` 的简化平面解析器读取，请勿使用 `[A, B]` 或多行列表写法。

直接运行仓库示例（链 `B` 为 Binder，链 `A` 为 SARS-CoV-2 核衣壳 NTD，PDB `6M3M`）：

```bash
bash scripts/reproduce.sh examples/input/17_100_6m3myellow_model.cif examples/input/chains.yaml
```

输出目录 `results/reproduce/` 包含：
- `candidates.csv`、`mutations.csv`、`papd_covalent.yaml`
- `af3/monomer/`（Binder + `PAPDGLY`）与 `af3/complex/`（靶标链 + Binder + `PAPDGLY`）

配体链号优先用 `C`，若已被占用则自动使用 `A–Z` 中第一个空闲字母；共价键始终连接配体 `C13` 与甘氨酸 `CA`（1-based 序列位置）。说明见 [data/LIGAND.md](data/LIGAND.md)。

### 打分 AlphaFold 3.0.1 输出

预测完成后，每个位点目录下包含 `seed-<seed>_sample-<sample>/<name>_model.cif`（也兼容旧的 `seed-1_sample*/*_model.cif`，样本数不限）：

```bash
python scripts/score_predictions.py \
  --complex-dir af3_complex_out \
  --monomer-dir af3_monomer_out \
  --n 20 \
  --output sites.csv
```

如果目录里尚未生成 `combined_analysis_results.csv`，脚本会自动先调用 `tict_toolkit.scoring.unified_analysis_runner`。

没有 AF3 结果时，也可以用 [examples/scoring/](examples/scoring/README.md) 中的最小示例直接验证打分步骤：

```bash
python scripts/score_sites.py \
  --complex-csv examples/scoring/complex_combined_analysis_results.csv \
  --monomer-csv examples/scoring/monomer_combined_analysis_results.csv \
  --n 2 \
  --output /tmp/example_sites.csv
```

### 分步命令

```bash
python scripts/analyze_residues.py --type interface --input-dir structures --chains B --output candidates.csv
python scripts/analyze_residues.py --type proximity --input-dir structures --query-chain B --target-chain A --cutoff 5 --output candidates.csv
python scripts/generate_mutations.py --input-csv candidates.csv --cif-dir structures --output mutations.csv
python scripts/generate_yaml.py --input-csv mutations.csv --template results/reproduce/papd_covalent.yaml --target-chain B --residue-chain B --output-dir yaml
python scripts/score_sites.py --complex-csv complex/combined_analysis_results.csv --monomer-csv monomer/combined_analysis_results.csv --n 20 --output sites.csv
```

---

## 打分公式

六个指标各自通过 sigmoid 转换后取等权平均（每项权重 `1/6`，`width = 0.2`）：

| 列 | 来源 | 方向 | 阈值 $T$ | 权重 |
| --- | --- | --- | --- | --- |
| `monomer_avg_rmsd` | 单体 RMSD | 越大越好 (+1) | 2 | 1/6 |
| `avg_rmsd` | 复合物 RMSD | 越小越好 (-1) | 1 | 1/6 |
| `monomer_avg_sasa` | 单体 SASA | 越大越好 (+1) | 100 | 1/6 |
| `avg_sasa` | 复合物 SASA | 越小越好 (-1) | 50 | 1/6 |
| `monomer_dihedral1_mean_final` | 单体二面角 | 越大越好 (+1) | 30 | 1/6 |
| `dihedral1_mean` | 复合物 `dihedral1_mean_final` | 越小越好 (-1) | 15 | 1/6 |

> `tict_toolkit/scoring/` 中同时保留了 `soft_gate_pareto.py` 和 `select_n.py` 作为备选/实验性方法，论文默认排序使用 `weighted_sigmoid.py`。

---

## TICT_GNN 主动学习模块

![TICT_GNN architecture](tict_gnn/assets/tict_gnn_architecture.svg)

```bash
cd tict_gnn
python scripts/prepare_graphs.py --config configs/my_target.yaml
python scripts/train_5fold.py --graph-pkl data/graphs/my_target_topk8.pkl --output-dir outputs/my_target --seed 42 --device cuda:0
python scripts/predict_ensemble.py --model-dir outputs/my_target --candidate-csv data/candidates.csv --embedding-dir data/embeddings --output-csv outputs/predictions.csv --embedding-format af3_monomer --filename-template '{name}_monomer_seed-1_embeddings.npz' --name-column mutation_id --device cuda:0
```

详见 [tict_gnn/README.md](tict_gnn/README.md) 与 [tict_gnn/NOTICE.md](tict_gnn/NOTICE.md)。

---

## 测试

```bash
pytest tests/ -v -m "not requires_pymol"
```

---

## 贡献者

- **Yeyu Su**（[@YeyuSu](https://github.com/YeyuSu)）— PAPD 位点筛选流程、AlphaFold 3 打分流水线与仓库维护。
- **Wei Xie**（[@twothsnd](https://github.com/twothsnd)）— `TICT_GNN` 主动学习模块作者（原仓库：[twothsnd/BindGraph](https://github.com/twothsnd/BindGraph)）。

---

## 致谢与协议

- 本仓库使用 [MIT 许可证](LICENSE)。
- `tict_gnn/` 由合作者 Wei Xie（[@twothsnd](https://github.com/twothsnd)）贡献，经本人同意自[上游仓库](https://github.com/twothsnd/BindGraph)合并而来（见 [tict_gnn/NOTICE.md](tict_gnn/NOTICE.md)）。
- `tict_toolkit/analysis/interfaceResidues_fixed.py` 源于 Jason Vertrees（2009）的 PyMOL 脚本，已为并行运行添加进程号后缀（见 [tict_toolkit/third_party/README.md](tict_toolkit/third_party/README.md)）。

---

## 引用

预印本即将发布，题目、作者和 DOI 将在发布后填入 [CITATION.cff](CITATION.cff)。
