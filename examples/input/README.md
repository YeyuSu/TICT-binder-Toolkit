# 示例

`example_model_0.cif` 只用于检查接线：链 B 的序列是 `MKLLVVVFCLAVLA`，第 10 位是 LEU。文件名里的 `_model_0` 会保留在位点 id 里。它不是实验结构。

`candidates.csv` 是已经选出的一个界面位点。界面分析本身还要 PyMOL 和 `interfaceResidues_fixed.py`。

示例没有原子坐标，不能靠 PyMOL 选点。运行时带上候选表：

```bash
bash scripts/reproduce.sh examples/input/example_model_0.cif examples/input/chains.yaml examples/input/candidates.csv
```

自己的复合物不要带第三个参数。命令会按 `chains.yaml` 选点。
