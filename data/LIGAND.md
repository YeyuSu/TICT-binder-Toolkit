# PAPDL

引入 PAPD 的化学定义，与当前代码一致。

- 预测输入里的 CCD 名称是 `PAPDL`。见 `templates/papd_covalent.yaml`。
- 共价键是配体原子 `C13` 接到 Binder 上该甘氨酸的 `CA`。
- AlphaFold 3 打分脚本在结构里找的残基名是 `PAPDGLY`。两次名字指同一次引入；打分不读取 `data/PAPDL.pkl`。
- `data/PAPDL.pkl` 是 RDKit `Mol` 的 pickle。本环境没有安装 RDKit，所以没有另存 SDF。安装 RDKit 后可以从这个 pickle 导出，不要手写坐标。
- 进入挑选的二面角是 `C15-C7-C8-C9`，经 `dihedral1_mean_final` 折叠。打分脚本还会计算 `dihedral_donor` 和 `dihedral3`，这两项不进入 soft gate。
