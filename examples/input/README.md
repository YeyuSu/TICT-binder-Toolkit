# 示例

`17_100_6m3myellow_model.cif` 是论文里用过的一个 Binder–靶标复合物，带原子坐标。链 A 是靶标（SARS-CoV-2 核衣壳蛋白 N 端结构域，对应 PDB 6M3M），138 个残基。链 B 是设计的 Binder，100 个残基。文件名去掉 `.cif` 就是结构 id。

链角色写在 `chains.yaml`：`binder_chain` 为 B，`partner_chains` 为 A，`site_rule` 为 `interface`。

这个文件可以做几何选点。需要本机有 PyMOL：

```bash
bash scripts/reproduce.sh examples/input/17_100_6m3myellow_model.cif examples/input/chains.yaml
```

自己的复合物走同一条命令，换成自己的 CIF 和 `chains.yaml`。
