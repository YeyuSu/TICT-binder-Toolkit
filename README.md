# PAPD 位点

别人给出 Binder–靶标复合物后，这个仓库做两件事：

1. 在 Binder 上列出可引入 PAPD 的位点：界面残基（dASA > 1.0），或距离配体/靶标链 5 Å 以内的残基。每个位点单独突变成甘氨酸。
2. 对每个位点分别预测 AlphaFold 3 复合物和单体后，用 soft gate 和帕累托层挑出预期能工作的位点。

论文用的预测程序是 AlphaFold 3.0.1。每个位点的输入是 `templates/template_PAPdscan.json`：配体由其中的 `userCCD` 定义为 `PAPDGLY`，`C13` 接到该甘氨酸的 `CA`。说明见 `data/LIGAND.md`。

`data/PAPDL.pkl` 和 `templates/papd_covalent.yaml` 是 Boltz2 用的，PAPD scan 不依赖它们。Boltz 亲和力不参与挑选。

## 安装

```bash
bash install_papd.sh
conda activate papd-sites
```

`environment.yml` 锁定 Python、NumPy、Pandas、Biopython、SciPy、PyMOL 和 RDKit。没有 conda 时，`pip install -r requirements.txt` 只装 Python 包，装不上 PyMOL 和 RDKit。

蛋白界面分析使用 `tict_toolkit/analysis/interfaceResidues_fixed.py`，并需要本机有 PyMOL。近邻 5 Å 分析不需要这个文件。

AlphaFold 3.0.1 不在这个环境里。`scripts/reproduce.sh` 会按 `templates/template_PAPdscan.json` 为每个突变写出一份 JSON，放在 `results/reproduce/af3/`。每个位点至少要有 5 个 `seed-1_sample*`，每个样本一个 `*_model.cif`。复合物和单体各跑一次：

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

这条命令用 PyMOL 选点，把每个位点突变成甘氨酸，并写出两套 AlphaFold 3.0.1 输入：`results/reproduce/af3/monomer/` 只有 Binder 和 PAPDGLY，`results/reproduce/af3/complex/` 再加上 `partner_chains` 的序列。仓库里的示例不能做几何选点，所以要带上已经写好的候选表：

```bash
bash scripts/reproduce.sh examples/input/example_model_0.cif examples/input/chains.yaml examples/input/candidates.csv
```

没有 AlphaFold 3 结果表时，命令停在这些输入文件。预测完成后：

```bash
PAPD_AF3_COMPLEX_CSV=complex/combined_analysis_results.csv \
PAPD_AF3_MONOMER_CSV=monomer/combined_analysis_results.csv \
PAPD_AF3_COMPLEX=complex \
PAPD_AF3_MONOMER=monomer \
PAPD_N=20 \
bash scripts/reproduce.sh examples/input/example_model_0.cif examples/input/chains.yaml
```

`PAPD_N=20` 时从帕累托第一层往下取满 20 个。某一层放进去会超出时，该层按三个 soft 分之和从高到低补满剩余名额。

链角色写在 `chains.yaml` 的 `binder_chain`，不要依赖默认的链 B。

## 挑选用的六列

| 列 | 来源 | 方向 | 阈值 |
| --- | --- | --- | --- |
| `monomer_avg_sasa` | 单体 SASA | 越大越好 | 100 |
| `avg_sasa` | 复合物 SASA | 越小越好 | 50 |
| `monomer_avg_rmsd` | 单体 RMSD | 越大越好 | 2 |
| `avg_rmsd` | 复合物 RMSD | 越小越好 | 1 |
| `monomer_dihedral1_mean_final` | 单体 `dihedral1_mean_final` | 越大越好 | 30 |
| `dihedral1_mean` | 复合物 `dihedral1_mean_final` | 越小越好 | 15 |

soft 分的宽度是阈值的 20%。三个物理分数是单体/复合物一对的平均：`SASA`、`RMSD`、`Dihedral`。传感倍数不参与。

输出表给使用者的是 `site`、`reason`、`structure_reference`，以及 `pareto_layer` 和 `selected`。`reason` 写出层号和三个 soft 分。别人用自己的复合物走同一条流程，不需要论文里的那批结果。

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

- `tict_toolkit/`：现行代码。`scoring/soft_gate_pareto.py` 和 `scoring/unified_analysis_runner.py` 是原打分脚本。
- `scripts/`：命令行入口。
- `templates/papd_covalent.yaml`：通用共价模板。旧的 MTX / SHP2 模板在 `archive/legacy/templates/`。
- `archive/legacy/`：带日期的旧脚本，不再作为入口。
- `archive/dev-notes/`：仓库整理笔记。

## 测试

```bash
pytest tests/test_contract.py tests/test_mutation.py -q
```
