# TICT-binder-Toolkit

[English](README.md) | **中文**

[![bioRxiv](https://img.shields.io/badge/bioRxiv-10.64898%2F2026.12.19.775462-b31b1b.svg)](https://www.biorxiv.org/content/10.64898/2026.12.19.775462v1)
[![CI](https://github.com/YeyuSu/TICT-binder-Toolkit/actions/workflows/test.yml/badge.svg)](https://github.com/YeyuSu/TICT-binder-Toolkit/actions/workflows/test.yml)
[![CodeQL](https://github.com/YeyuSu/TICT-binder-Toolkit/actions/workflows/codeql.yml/badge.svg)](https://github.com/YeyuSu/TICT-binder-Toolkit/actions/workflows/codeql.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue.svg)](https://www.python.org/)

用于 **PAPD 非天然氨基酸（UAA）位点筛选**、**AlphaFold 3 结构打分** 以及 **TICT_GNN 主动学习筛选** 的模块化工具包。

![TICT-binder-Toolkit overview](assets/overview.png)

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

## 运行环境与硬件说明

| 阶段 | 计算设备 | 环境 | 说明 |
| --- | --- | --- | --- |
| 选点与 AF3 输入生成 | CPU | `papd-sites`（PyMOL + RDKit） | 轻量，耗时随复合物和候选位点数量增长 |
| 结构预测（外部运行） | GPU（推荐） | **AlphaFold 3.0.1**（未内置） | 对生成的 `af3/complex` 与 `af3/monomer` JSON 在外部运行 |
| 六指标打分 | CPU | `papd-sites` 或 `pip` 安装 | 已有 `combined_analysis_results.csv` 时很快；CIF 解析随样本数增长 |
| `TICT_GNN` 训练与集成预测 | GPU（推荐）或 CPU | `tict_gnn`（PyTorch >= 2.0） | 5 折交叉验证，耗时取决于样本量与设备 |

---

## 目录结构

```text
TICT-binder-Toolkit/
├── assets/                    # 仓库整体示意图
├── tict_toolkit/              # PAPD 位点筛选、突变、模板与打分核心包
├── scripts/                   # PAPD 位点工作流命令行入口
├── templates/                 # AlphaFold 3 (template_PAPdscan.json) 与 Boltz2 (papd_covalent.yaml) 模板
├── data/                      # 配体说明 (LIGAND.md) 与 Boltz2 可选文件 (PAPDL.pkl)
├── examples/
│   ├── input/                 # 论文示例复合物（6M3M NTD + 设计的 Binder）
│   └── scoring/               # 17_100_6m3myellow_model 的真实 28 位点 AF3 指标表与预期输出
├── tict_gnn/                  # TICT_GNN 主动学习模块（PyTorch）
├── tests/                     # 单元测试与契约测试
├── environment.yml            # PAPD 位点工作流 conda 环境（含 PyMOL 与 RDKit）
├── environment.tict_gnn.yml   # TICT_GNN 独立 conda 环境（含 PyTorch）
├── pyproject.toml             # PEP 621 打包配置
├── CITATION.cff               # 软件引用元数据（预印本上线后补充）
└── LICENSE                    # MIT 许可证
```

> 旧版 v1 脚本与历史整理笔记已从默认分支移除，仍可在 Git 历史 tag `v1.0.0`、`v2.0.0` 中查阅。

---

## 模块与脚本分工

| 脚本 / 模块 | 用途 | 定位 |
| --- | --- | --- |
| `scripts/reproduce.sh` | 一键串联：选点 → 突变 → AF3 输入生成（及可选打分） | **核心流程** |
| `scripts/propose_sites.py` | 被 `reproduce.sh` 调用，生成候选表和 AF3 3.0.1 复合物/单体 JSON | **核心流程** |
| `scripts/score_predictions.py` | 自动提取结构指标（若缺失）、合并复合物/单体表并排序取前 *N* | **核心流程** |
| `scripts/score_sites.py` | 基于已有 `combined_analysis_results.csv` 直接打分排序 | **核心流程** |
| `tict_gnn/scripts/*.py` | `prepare_graphs.py`、`train_5fold.py`、`predict_ensemble.py` | **核心流程** |
| `scripts/analyze_residues.py` | 独立运行界面（`dASA`）或近邻（`Å`）残基分析 | 分步工具 |
| `scripts/generate_mutations.py` | 独立生成甘氨酸突变表 | 分步工具 |
| `scripts/generate_yaml.py` | 独立生成 Boltz2 共价 YAML | 可选（Boltz2） |
| `scripts/filter_binders.py` | 按 AF3 `ipTM` 或 Boltz2 binding probability 粗筛 | 可选 / 辅助 |
| `scripts/analyze_results.py` | 汇总 Boltz2 亲和力结果 | 可选 / 辅助 |
| `tict_toolkit/scoring/soft_gate_pareto.py`, `select_n.py` | 备选的 Pareto 前沿筛选工具 | 可选 / 实验性 |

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

> 注意：`reproduce.sh` 面向蛋白–蛋白复合物；小分子与 DNA 体系请使用 `scripts/analyze_residues.py --type proximity` 与 `scripts/filter_binders.py`。`chains.yaml` 由 `tict_toolkit/pipeline.py:load_chains` 的简化平面解析器读取，请勿使用 `[A, B]` 或多行列表写法。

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

没有 AF3 结果时，也可以直接用 [examples/scoring/](examples/scoring/README.md) 中 `17_100_6m3myellow_model` 的 **真实 28 位点 AF3 指标表** 验证打分步骤：

```bash
python scripts/score_sites.py \
  --complex-csv examples/scoring/complex_combined_analysis_results.csv \
  --monomer-csv examples/scoring/monomer_combined_analysis_results.csv \
  --binder-chain B \
  --n 5 \
  --output /tmp/example_sites.csv
```

排名前 5 位点（[examples/scoring/expected_sites.csv](examples/scoring/expected_sites.csv)，`--binder-chain B --n 5`）：

| `site` | `rank` | `score` | `selected` | `avg_rmsd` | `monomer_avg_rmsd` | `avg_sasa` | `monomer_avg_sasa` | `dihedral1_mean` | `monomer_dihedral1_mean_final` |
| --- | ---: | ---: | :---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `17_100_6m3myellow_met21:B` | 1 | `0.6837` | `True` | 2.0652 | 3.8892 | 20.8540 | 132.9620 | 17.2740 | 80.0920 |
| `17_100_6m3myellow_tyr33:B` | 2 | `0.6576` | `True` | 1.7871 | 3.4054 | 18.1880 | 208.4460 | 68.8840 | 85.8660 |
| `17_100_6m3myellow_val63:B` | 3 | `0.6445` | `True` | 0.9654 | 2.6987 | 42.9540 | 128.4080 | 52.8640 | 66.9280 |
| `17_100_6m3myellow_phe47:B` | 4 | `0.6198` | `True` | 1.0840 | 2.2057 | 29.7200 | 133.5660 | 71.4980 | 50.9340 |
| `17_100_6m3myellow_leu25:B` | 5 | `0.6091` | `True` | 2.4121 | 2.6746 | 35.1200 | 202.1840 | 40.4160 | 88.1100 |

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

- **二面角折叠公式**：单体与复合物两侧均先对 `C15-C7-C8-C9` 取 `mean(|angle|)`，再按 `dihedral1_mean_final = min(dihedral1_mean, 180 - dihedral1_mean)` 折叠到 `[0°, 90°]` 后参与打分。
- **置信度指标（`ipTM` / `pLDDT`）**：用于上游 Binder/结构预筛选（`scripts/filter_binders.py`），最终位点打分仅使用上述 6 个 PAPD 特异指标。

---

## TICT_GNN 主动学习模块

![TICT_GNN architecture](tict_gnn/assets/tict_gnn_architecture.svg)

```bash
cd tict_gnn
python scripts/prepare_graphs.py --config configs/my_target.yaml
python scripts/train_5fold.py --graph-pkl data/graphs/my_target_topk8.pkl --output-dir outputs/my_target --seed 42 --device cuda:0
python scripts/predict_ensemble.py --model-dir outputs/my_target --candidate-csv data/candidates.csv --embedding-dir data/embeddings --output-csv outputs/predictions.csv --embedding-format af3_monomer --filename-template '{name}_monomer_seed-1_embeddings.npz' --name-column mutation_id --device cuda:0
```

### 输入数据格式说明

- **标签 / 候选 CSV**：通过 `name_column`（对应 embedding 文件名模板）和 `activity_column`（训练目标值）指定。
- **Embedding（`.npz`）**：默认维度 `single: (L, 384)`、`pair: (L, L, 128)`，支持三种格式：

| 格式（`embedding_format`） | Single 键名 | Pair 键名 |
| --- | --- | --- |
| `boltz2` | `s[0]` | `z[0]` |
| `af3_monomer` | `single_embeddings` | `pair_embeddings` |
| `custom` | 自定义 `single_key` | 自定义 `pair_key` |

大文件（`.npz`、`.pkl`、`.pth`）已被 `.gitignore` 排除，请放在本地 `tict_gnn/data/`、`tict_gnn/outputs/` 或 `tict_gnn/checkpoints/`。详见 [tict_gnn/README.md](tict_gnn/README.md) 与 [tict_gnn/docs/algorithm.md](tict_gnn/docs/algorithm.md)。

---

## 测试

```bash
pytest tests/ -v -m "not requires_pymol"
```

---

## 常见问题（FAQ）

- **提示 `PyMOL was not found on PATH`**：先激活 `conda activate papd-sites`，或者在 `bash scripts/reproduce.sh` 第三个参数传入预先准备好的 `candidates.csv`。
- **`chains.yaml` 解析失败**：`load_chains` 只支持扁平的 `key: value` 行（例如 `partner_chains: A, D`），请勿使用 `[A, D]` 或多行缩进列表。
- **配体链号不是 `C`**：若 Binder 或靶标链已占用 `C`，程序会自动改用 `A–Z` 里第一个空闲字母防止重名，共价键（`C13`–`CA`）不变。
- **AF3 JSON 中 `unpairedMsa` / `pairedMsa` 为空**：默认模板保持空字符串以便快速生成；如你的 AF3 流程需要 MSA，可自行填充。
- **AF3 输出目录格式**：同时兼容 AF3 3.0.1 的 `seed-<seed>_sample-<sample>/<name>_model.cif` 和旧版 `seed-1_sample*/*_model.cif`，样本数不限（1 个也可计算）。
- **无 GPU 运行 `TICT_GNN`**：将 `--device cuda:0` 改为 `--device cpu`。

---

## 协议

- 本仓库使用 [MIT 许可证](LICENSE)。
- `tict_toolkit/analysis/interfaceResidues_fixed.py` 源于 Jason Vertrees（2009）的 PyMOL 脚本，已为并行运行添加进程号后缀（见 [tict_toolkit/third_party/README.md](tict_toolkit/third_party/README.md)）。

---

## 引用

如果本工具对你的研究有所帮助，请引用我们的 bioRxiv 预印本（另见 [CITATION.cff](CITATION.cff)）：

> Jiang, Y., Su, Y., Zhang, W., Xie, W., Zhang, J., Li, Y., Huang, Y., Lou, X., Zheng, S., & Liu, T. (2026). *De novo design of target-activated fluorogenic proteins with an expanded amino acid alphabet.* **bioRxiv**. https://doi.org/10.64898/2026.12.19.775462

```bibtex
@article{jiang2026fluorogenic,
  title   = {De novo design of target-activated fluorogenic proteins with an expanded amino acid alphabet},
  author  = {Jiang, Yihaofan and Su, Yeyu and Zhang, Wei and Xie, Wei and Zhang, Jiayi and Li, Yuxuan and Huang, Yanjie and Lou, Xiaoding and Zheng, Shuangjia and Liu, Tao},
  journal = {bioRxiv},
  year    = {2026},
  month   = dec,
  doi     = {10.64898/2026.12.19.775462},
  url     = {https://www.biorxiv.org/content/10.64898/2026.12.19.775462v1}
}
```
