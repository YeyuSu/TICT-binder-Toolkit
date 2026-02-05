# TICT-binder-Toolkit 项目重构计划

## 一、项目概述

### 工作流程
1. **筛选阶段**：根据AF3/Boltz2打分筛选binder
   - 蛋白-蛋白/蛋白-DNA：使用AlphaFold3的ipTM指标（阈值>0.75）
   - 蛋白-小分子：使用Boltz2的binding_probability_binary指标（阈值>0.5）

2. **界面残基分析阶段**：
   - 蛋白质binder：分析interface残基
   - 小分子binder：分析小分子周围5Å范围内的残基
   - DNA binder：分析DNA分子周围5Å范围内的残基

3. **突变生成阶段**：将界面残基突变为G，生成突变序列

4. **YAML生成阶段**：将突变序列转换为Boltz2可识别的YAML输入文件

5. **结果分析阶段**：批量分析亲和力和二面角

## 二、目标目录结构

```
TICT-binder-Toolkit/
├── README.md                    # 项目主文档
├── LICENSE                       # 许可证文件
├── requirements.txt              # Python依赖
├── setup.py                      # 安装脚本（可选）
├── .gitignore                   # Git忽略文件
│
├── tict_toolkit/                # 主包目录
│   ├── __init__.py
│   ├── config.py                # 配置管理
│   │
│   ├── filtering/               # 筛选模块
│   │   ├── __init__.py
│   │   ├── af3_filter.py         # AF3 ipTM筛选
│   │   └── boltz2_filter.py      # Boltz2筛选
│   │
│   ├── analysis/                # 分析模块
│   │   ├── __init__.py
│   │   ├── interface_residues.py # 界面残基分析（蛋白-蛋白）
│   │   ├── proximity_residues.py # 近邻残基分析（小分子/DNA）
│   │   └── affinity_analysis.py  # 亲和力分析
│   │
│   ├── mutation/                 # 突变生成模块
│   │   ├── __init__.py
│   │   ├── generator.py          # 突变生成器
│   │   └── sequence_parser.py    # 序列解析工具
│   │
│   ├── yaml_generator/           # YAML生成模块
│   │   ├── __init__.py
│   │   └── generator.py          # YAML生成器
│   │
│   └── utils/                    # 工具模块
│       ├── __init__.py
│       ├── cif_parser.py         # CIF文件解析
│       ├── pymol_utils.py        # PyMOL工具函数
│       └── file_utils.py         # 文件操作工具
│
├── scripts/                      # 命令行脚本
│   ├── filter_binders.py         # 筛选binder
│   ├── analyze_residues.py       # 分析残基
│   ├── generate_mutations.py    # 生成突变
│   ├── generate_yaml.py         # 生成YAML
│   └── analyze_results.py       # 分析结果
│
├── data/                         # 数据文件
│   └── PAPDL.pkl                 # PAPd配体数据
│
├── templates/                    # YAML模板
│   ├── protein_binder.yaml
│   ├── smallmolecule_binder.yaml
│   └── dna_binder.yaml
│
├── examples/                     # 示例和教程
│   ├── workflow_example.md
│   └── example_data/
│
└── tests/                        # 测试文件
    ├── __init__.py
    └── test_*.py
```

## 三、重构步骤

### 阶段1：基础结构搭建
1. ✅ 创建新的目录结构
2. ✅ 创建README.md文档
3. ✅ 创建requirements.txt
4. ✅ 创建.gitignore
5. ✅ 创建配置文件

### 阶段2：模块化重构
1. **筛选模块** (`tict_toolkit/filtering/`)
   - 整合 `parse_af3_iptm_pae_binder_parellel_v3_20260122.py` → `af3_filter.py`
   - 创建 `boltz2_filter.py`（如果还没有）

2. **分析模块** (`tict_toolkit/analysis/`)
   - 整合 `analyze_interface_residues_parallel_new_20260122.py` → `interface_residues.py`
   - 整合 `analyze_chainB_5A_chainAresidues_boltzgen_parallel_20260130.py` → `proximity_residues.py`
   - 整合 `batch_affinity_analysis_final_ver3.py` → `affinity_analysis.py`

3. **突变生成模块** (`tict_toolkit/mutation/`)
   - 整合所有 `generate_mutations*.py` → `generator.py`
   - 提取序列解析逻辑 → `sequence_parser.py`

4. **YAML生成模块** (`tict_toolkit/yaml_generator/`)
   - 整合 `generate_yaml_from_csv_v2.py` → `generator.py`

5. **工具模块** (`tict_toolkit/utils/`)
   - 提取CIF解析逻辑
   - 提取PyMOL工具函数
   - 提取文件操作工具

### 阶段3：命令行接口
1. 创建统一的CLI入口点
2. 每个主要功能对应一个脚本
3. 使用argparse或click实现命令行参数

### 阶段4：文档和测试
1. 编写完整的README
2. 编写API文档
3. 添加使用示例
4. 编写单元测试（可选）

### 阶段5：清理和迁移
1. 将旧脚本移动到 `archive/` 目录
2. 更新所有导入路径
3. 测试完整工作流
4. 准备GitHub发布

## 四、命名规范

### 文件命名
- Python模块：`snake_case.py`
- 脚本文件：`snake_case.py`
- 配置文件：`snake_case.yaml` 或 `snake_case.json`

### 函数命名
- 函数：`snake_case()`
- 类：`PascalCase`
- 常量：`UPPER_SNAKE_CASE`

### 版本管理
- 使用语义化版本号（如 v1.0.0）
- 在 `__init__.py` 中定义版本号
- 不在文件名中包含日期或版本号

## 五、依赖管理

### 必需依赖
- Python >= 3.7
- BioPython
- PyMOL (通过subprocess调用)
- pandas
- numpy

### 可选依赖
- click (用于更好的CLI)
- tqdm (进度条)

## 六、GitHub准备

### 必需文件
1. `README.md` - 项目说明、安装、使用
2. `LICENSE` - 许可证（MIT/Apache等）
3. `requirements.txt` - Python依赖
4. `.gitignore` - Git忽略规则
5. `CONTRIBUTING.md` - 贡献指南（可选）
6. `CHANGELOG.md` - 更新日志（可选）

### 文档要求
- 清晰的项目描述
- 安装说明
- 使用示例
- API文档
- 常见问题

## 七、向后兼容性

### 迁移策略
1. 保留旧脚本在 `archive/` 目录
2. 提供迁移指南
3. 新接口保持与旧接口类似的参数

## 八、实施优先级

### 高优先级（必须）
1. ✅ 创建目录结构
2. ✅ 创建README和基础文档
3. ✅ 创建requirements.txt
4. ✅ 重构核心模块

### 中优先级（重要）
1. 创建命令行接口
2. 添加使用示例
3. 编写测试

### 低优先级（可选）
1. 性能优化
2. 添加更多功能
3. 创建Web界面

## 九、时间估算

- 阶段1（基础结构）：1-2小时
- 阶段2（模块化）：4-6小时
- 阶段3（CLI接口）：2-3小时
- 阶段4（文档测试）：2-3小时
- 阶段5（清理迁移）：1-2小时

**总计：10-16小时**

## 十、注意事项

1. **保持功能完整性**：确保重构后所有功能都能正常工作
2. **测试每个模块**：重构后立即测试
3. **文档同步更新**：代码变更时同步更新文档
4. **版本控制**：使用Git管理，每个阶段提交一次
5. **备份旧代码**：不要直接删除，先移动到archive



