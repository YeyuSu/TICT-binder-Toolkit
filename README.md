# PAPD 位点

别人给出 Binder–靶标复合物后，这个仓库做两件事：

1. 在 Binder 上列出可引入 PAPD 的位点：界面残基（dASA > 1.0），或距离配体/靶标链 5 Å 以内的残基。每个位点单独突变成甘氨酸。
2. 对每个位点分别预测 AlphaFold 3 复合物和单体后，用六个指标的 sigmoid 加权平均排序，取得分最高的位点。

论文用的预测程序是 AlphaFold 3.0.1。每个位点的输入是 `templates/template_PAPdscan.json`：配体由其中的 `userCCD` 定义为 `PAPDGLY`，`C13` 接到该甘氨酸的 `CA`。说明见 `data/LIGAND.md`。

`data/PAPDL.pkl` 和 `templates/papd_covalent.yaml` 是 Boltz2 用的，PAPD scan 不依赖它们。Boltz 亲和力不参与挑选。

## 安装

```bash
bash install_papd.sh
conda activate papd-sites
```

`environment.yml` 锁定 Python、NumPy、Pandas、Biopython、SciPy、PyMOL 和 RDKit。没有 conda 时，`pip install -r requirements.txt` 只装 Python 包，装不上 PyMOL 和 RDKit。

蛋白界面分析使用 `tict_toolkit/analysis/interfaceResidues_fixed.py`，并需要本机有 PyMOL。近邻 5 Å 分析不需要这个文件。

AlphaFold 3.0.1 不在这个环境里。`scripts/reproduce.sh` 按 `templates/template_PAPdscan.json` 写出两套输入：`results/reproduce/af3/monomer/` 和 `results/reproduce/af3/complex/`。预测输出可以是原来的 `seed-1_sample*/*_model.cif`，也可以是 AlphaFold 3.0.1 自己的 `seed-<seed>_sample-<sample>/<name>_model.cif`。样本数不限，有一个也能算。复合物和单体各跑一次：

```bash
python -m tict_toolkit.scoring.unified_analysis_runner --path <复合物目录> --output-dir <复合物输出>
python -m tict_toolkit.scoring.unified_analysis_runner --path <单体目录> --output-dir <单体输出>
```

两次都写出 `combined_analysis_results.csv`。脚本本身不分单体或复合物。

## 一条命令

准备自己的复合物 `complex.cif` 和链角色文件。`binder_chain` 是要引入 PAPD 的链，`partner_chains` 是靶标链。`site_rule` 用 `interface`（蛋白界面，dASA）或 `proximity`（5 Å）。文件名去掉 `.cif` 就是结构 id。

```bash
bash scripts/reproduce.sh complex.cif chains.yaml
```

这条命令用 PyMOL 选点。界面模式会对照 `partner_chains` 里的每一条链。然后把每个位点突变成甘氨酸，并写出两套 AlphaFold 3.0.1 输入：`results/reproduce/af3/monomer/` 只有 Binder 和 PAPDGLY，`results/reproduce/af3/complex/` 再加上这些靶标链的序列。PAPDGLY 的链号优先用 C；如果 Binder 或靶标已经占用 C，就改用下一个空闲字母。键仍然是配体 `C13` 接到甘氨酸 `CA`。仓库里的示例带原子坐标，可以直接选点：

```bash
bash scripts/reproduce.sh examples/input/17_100_6m3myellow_model.cif examples/input/chains.yaml
```

示例里链 B 是 Binder，链 A 是靶标。说明见 `examples/input/README.md`。

没有 AlphaFold 3 结果时，命令停在这些输入文件。预测完成后，把两个输出目录交给打分命令。可以传很多位点的上一级目录，也可以传单个任务目录（它的子目录就是 `seed-*_sample-*`）。目录里还没有 `combined_analysis_results.csv` 时，它会先算六个结构指标：

```bash
python scripts/score_predictions.py \
  --complex-dir af3_complex_out \
  --monomer-dir af3_monomer_out \
  --n 20 \
  --output sites.csv
```

`--n 20` 取得分最高的 20 个。分数是六个 sigmoid 的平均，每一项权重都是 1/6。

链角色写在 `chains.yaml` 的 `binder_chain`，不要依赖默认的链 B。

## 分数

六列的顺序、方向和阈值如下。`s_i = sigmoid(方向 × (x/T - 1) / 0.2)`，位点分数是这六个 `s_i` 的平均。

| 列 | 来源 | 方向 | 阈值 T | 权重 |
| --- | --- | --- | --- | --- |
| `monomer_avg_rmsd` | 单体 RMSD | 越大越好 | 2 | 1/6 |
| `avg_rmsd` | 复合物 RMSD | 越小越好 | 1 | 1/6 |
| `monomer_avg_sasa` | 单体 SASA | 越大越好 | 100 | 1/6 |
| `avg_sasa` | 复合物 SASA | 越小越好 | 50 | 1/6 |
| `monomer_dihedral1_mean_final` | 单体二面角 | 越大越好 | 30 | 1/6 |
| `dihedral1_mean` | 复合物 `dihedral1_mean_final` | 越小越好 | 15 | 1/6 |

输出表给出 `site`、`score`、`rank`、`reason` 和 `structure_reference`。别人用自己的复合物走同一条流程。

## 分步命令

```bash
python scripts/analyze_residues.py --type interface --input-dir structures --chains B --output candidates.csv
python scripts/analyze_residues.py --type proximity --input-dir structures --query-chain B --target-chain A --cutoff 5 --output candidates.csv
python scripts/generate_mutations.py --input-csv candidates.csv --cif-dir structures --output mutations.csv
python scripts/generate_yaml.py --input-csv mutations.csv --template results/papd_covalent.yaml --target-chain B --residue-chain B --output-dir yaml
python scripts/score_sites.py --complex-csv complex/combined_analysis_results.csv --monomer-csv monomer/combined_analysis_results.csv --n 20 --output sites.csv
```

结构 id 使用 CIF 文件名的 stem，不再删掉 `_model`。

## 目录

- `tict_toolkit/`：现行代码。位点分数在 `scoring/weighted_sigmoid.py`。`scoring/unified_analysis_runner.py` 计算六个结构指标。
- `scripts/`：命令行入口。
- `templates/papd_covalent.yaml`：通用共价模板。旧的 MTX / SHP2 模板在 `archive/legacy/templates/`。
- `archive/legacy/`：带日期的旧脚本，不再作为入口。
- `archive/dev-notes/`：仓库整理笔记。

## 测试

```bash
pytest tests/test_contract.py tests/test_mutation.py -q
```

## 引用

论文尚未发表。题目、作者和 DOI 留空，发表后再填。软件引用见 `CITATION.cff`。

```
title:
authors:
doi:
```
