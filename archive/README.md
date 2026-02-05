# 旧代码归档

本目录包含重构前的旧脚本文件，保留用于参考和向后兼容。

## 目录结构

- `old_scripts/` - 根目录下的旧脚本
- `src/` - src目录下的旧脚本

## 文件说明

### 筛选脚本
- `parse_af3_iptm_pae_binder_parellel_v3_20260122.py` - AF3 ipTM筛选（已重构为 `tict_toolkit/filtering/af3_filter.py`）

### 分析脚本
- `analyze_interface_residues_parallel_new_20260122.py` - 界面残基分析（已重构为 `tict_toolkit/analysis/interface_residues.py`）
- `analyze_chainB_5A_chainAresidues_boltzgen_parallel_20260130.py` - 近邻残基分析（已重构为 `tict_toolkit/analysis/proximity_residues.py`）
- `batch_affinity_analysis_final_ver3.py` - 亲和力分析（已重构为 `tict_toolkit/analysis/affinity_analysis.py`）

### 突变生成脚本
- `generate_mutations_v2.py` - 通用突变生成（已重构为 `tict_toolkit/mutation/generator.py`）
- `generate_mutations_chainB_5A_chainA_residues_boltz2_20260130.py` - Boltz2突变生成（已整合）
- `generate_mutations_chainB_chainC_5A_chainA_residues.py` - DNA突变生成（已整合）

### YAML生成脚本
- `generate_yaml_from_csv_v2.py` - YAML生成（已重构为 `tict_toolkit/yaml_generator/generator.py`）

## 迁移指南

所有旧脚本的功能都已整合到新的模块化结构中。使用新的命令行接口：

```bash
# 旧: python parse_af3_iptm_pae_binder_parellel_v3_20260122.py
# 新: python scripts/filter_binders.py --type af3 --input-dir ./results

# 旧: python analyze_interface_residues_parallel_new_20260122.py
# 新: python scripts/analyze_residues.py --type interface --input-dir ./structures

# 旧: python generate_mutations_v2.py
# 新: python scripts/generate_mutations.py --input-csv interface_residues.csv

# 旧: python generate_yaml_from_csv_v2.py
# 新: python scripts/generate_yaml.py --input-csv mutations.csv --template templates/template.yaml

# 旧: python batch_affinity_analysis_final_ver3.py
# 新: python scripts/analyze_results.py --input-dir ./results
```

## 注意事项

- 旧脚本保留在此目录中，但不再维护
- 建议使用新的模块化代码和命令行接口
- 如有问题，请参考新的README.md和文档

