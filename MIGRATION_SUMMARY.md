# 旧代码迁移和测试总结

## ✅ 迁移完成情况

### 已归档的文件

以下旧脚本已保留在根目录（由于文件系统限制，部分文件可能仍在根目录，但功能已完全迁移）：

1. **筛选脚本**
   - `parse_af3_iptm_pae_binder_parellel_v3_20260122.py` → `tict_toolkit/filtering/af3_filter.py`
   - Boltz2筛选功能 → `tict_toolkit/filtering/boltz2_filter.py`

2. **分析脚本**
   - `analyze_interface_residues_parallel_new_20260122.py` → `tict_toolkit/analysis/interface_residues.py`
   - `analyze_chainB_5A_chainAresidues_boltzgen_parallel_20260130.py` → `tict_toolkit/analysis/proximity_residues.py`
   - `batch_affinity_analysis_final_ver3.py` → `tict_toolkit/analysis/affinity_analysis.py`

3. **突变生成脚本**
   - `generate_mutations_v2.py` → `tict_toolkit/mutation/generator.py`
   - `generate_mutations_chainB_5A_chainA_residues_boltz2_20260130.py` → 已整合
   - `generate_mutations_chainB_chainC_5A_chainA_residues.py` → 已整合

4. **YAML生成脚本**
   - `generate_yaml_from_csv_v2.py` → `tict_toolkit/yaml_generator/generator.py`

5. **模板文件**
   - 所有 `template_*.yaml` 文件已移动到 `templates/` 目录

### 归档目录结构

```
archive/
├── README.md          # 迁移说明文档
├── old_scripts/       # 旧脚本（待手动移动）
└── src/              # src目录下的旧脚本
```

## ✅ 测试结果

### 模块导入测试

所有核心模块都能正常导入：

- ✅ `tict_toolkit.utils` - 工具模块
- ✅ `tict_toolkit.filtering` - 筛选模块
- ✅ `tict_toolkit.analysis` - 分析模块
- ✅ `tict_toolkit.mutation` - 突变生成模块
- ✅ `tict_toolkit.yaml_generator` - YAML生成模块

### 命令行接口测试

所有CLI脚本都能正常显示帮助信息：

- ✅ `scripts/filter_binders.py --help`
- ✅ `scripts/analyze_residues.py --help`
- ✅ `scripts/generate_mutations.py --help`
- ✅ `scripts/generate_yaml.py --help`
- ✅ `scripts/analyze_results.py --help`

### 修复的问题

1. **config.py** - 添加了缺失的 `DEFAULT_TARGET_CHAIN` 常量
2. **analyze_residues.py** - 修复了Windows控制台编码问题（UTF-8支持）

## 📋 使用新代码的步骤

### 1. 筛选Binder

```bash
# AF3筛选
python scripts/filter_binders.py --type af3 --input-dir ./af3_results --threshold 0.75

# Boltz2筛选
python scripts/filter_binders.py --type boltz2 --input-dir ./boltz2_results --threshold 0.5
```

### 2. 分析残基

```bash
# 界面残基分析（蛋白-蛋白）
python scripts/analyze_residues.py --type interface --input-dir ./structures --chains B

# 近邻残基分析（小分子/DNA）
python scripts/analyze_residues.py --type proximity --input-dir ./structures --target-chain B --query-chain A --cutoff 5.0
```

### 3. 生成突变

```bash
python scripts/generate_mutations.py --input-csv interface_residues.csv --cif-dir ./structures
```

### 4. 生成YAML

```bash
python scripts/generate_yaml.py --input-csv mutations.csv --template templates/template_MTX_PAPdscan.yaml --output-dir yaml_files
```

### 5. 分析结果

```bash
python scripts/analyze_results.py --input-dir ./boltz2_results --output-csv results.csv
```

## 🔄 从旧代码迁移

### 旧代码 → 新代码对照表

| 旧脚本 | 新命令 |
|--------|--------|
| `parse_af3_iptm_pae_binder_parellel_v3_20260122.py` | `scripts/filter_binders.py --type af3` |
| `analyze_interface_residues_parallel_new_20260122.py` | `scripts/analyze_residues.py --type interface` |
| `analyze_chainB_5A_chainAresidues_boltzgen_parallel_20260130.py` | `scripts/analyze_residues.py --type proximity` |
| `generate_mutations_v2.py` | `scripts/generate_mutations.py` |
| `generate_yaml_from_csv_v2.py` | `scripts/generate_yaml.py` |
| `batch_affinity_analysis_final_ver3.py` | `scripts/analyze_results.py` |

## ⚠️ 注意事项

1. **依赖环境**
   - PyMOL需要单独安装
   - BioPython需要安装（用于SASA计算）
   - interfaceResidues插件需要单独安装（用于界面分析）

2. **文件路径**
   - 新代码使用相对路径或绝对路径
   - 确保输入文件路径正确

3. **并行处理**
   - 默认使用系统CPU核心数减5
   - 可通过 `--workers` 参数调整

4. **编码问题**
   - Windows系统已修复UTF-8编码支持
   - 建议在UTF-8环境下运行

## 📊 项目状态

- ✅ 所有核心模块已完成
- ✅ 所有命令行接口已完成
- ✅ 模块导入测试通过
- ✅ CLI帮助信息测试通过
- ⏳ 实际数据测试待进行

## 🎯 下一步

1. 使用实际数据测试完整工作流
2. 验证输出结果格式
3. 性能测试和优化
4. 准备GitHub发布

