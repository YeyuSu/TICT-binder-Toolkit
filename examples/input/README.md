# 示例

`example_model_0.cif` 只用于检查接线：链 B 的序列是 `MKLLVVVFCLAVLA`，第 10 位是 LEU。文件名里的 `_model_0` 会保留在位点 id 里。它不是实验结构。

`candidates.csv` 是已经选出的一个界面位点。界面分析本身还要 PyMOL 和 `interfaceResidues_fixed.py`。

```bash
bash scripts/reproduce.sh examples/input/example_model_0.cif examples/input/chains.yaml
```

没有 AlphaFold 3 结果时，命令停在突变 CSV 和 YAML。挑选时设置：

```bash
PAPD_AF3_COMPLEX_CSV=... PAPD_AF3_MONOMER_CSV=... PAPD_N=20 bash scripts/reproduce.sh examples/input/example_model_0.cif examples/input/chains.yaml
```
