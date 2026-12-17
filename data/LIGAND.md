# PAPD 配体

论文预测用的是 AlphaFold 3.0.1。每个位点的输入是 `templates/template_PAPdscan.json`。

- 配体写在 JSON 的 `userCCD` 里，CCD 名是 `PAPDGLY`。
- 共价键是配体原子 `C13` 接到 Binder 上该甘氨酸的 `CA`。残基位置是它在序列中的序号。
- 配体链号优先用 C。Binder 或任一靶标链已经是 C 时，改用 A–Z 里第一个空闲字母。化学不变，只是避免 JSON 里出现两条同名链。
- 打分脚本在预测结构里找的残基名也是 `PAPDGLY`。

`data/PAPDL.pkl` 和 `templates/papd_covalent.yaml` 是 Boltz2 用的。PAPD scan 的 AlphaFold 3 路径不读这个 pickle。文件留在仓库里，给需要 Boltz2 的人用。

进入挑选的二面角是 `C15-C7-C8-C9`，经 `dihedral1_mean_final` 折叠。打分脚本还会计算 `dihedral_donor` 和 `dihedral3`，这两项不进入 soft gate。
