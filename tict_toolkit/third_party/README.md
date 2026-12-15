# interfaceResidues_fixed

蛋白–蛋白界面位点使用 PyMOL 脚本里的 `interfaceResidues_fixed.interfaceResidues`。

仓库里没有这个文件。调用位于 `tict_toolkit/analysis/interface_residues.py`：

```text
interfaceResidues(complex_obj, "c. <binder链>", "c. <另一条链>", cutoff=1.0, selName=...)
```

dASA 写在 selection 的 b-factor 里，阈值默认 1.0。把作者使用的 `interfaceResidues_fixed.py` 放到本目录后再跑界面分析。不要换成另一份未核对的 interfaceResidues。

近邻 5 Å 分析不依赖这个文件。
