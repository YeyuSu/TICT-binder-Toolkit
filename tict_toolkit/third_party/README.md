# interfaceResidues_fixed

作者提供的界面脚本在 `tict_toolkit/analysis/interfaceResidues_fixed.py`。

PyMOL 子进程从 `tict_toolkit/analysis/` 导入它。函数是 `interfaceResidues(complex, "c. <binder链>", "c. <另一条链>", cutoff=1.0, selName=...)`。dASA 写在 selection 的 b-factor 里，默认阈值 1.0。

原作者是 Jason Vertrees（2009）。当前这份给临时对象加了进程号，避免并行时选择名冲突。不要换成另一份未核对的 interfaceResidues。

近邻 5 Å 分析不依赖这个文件。
