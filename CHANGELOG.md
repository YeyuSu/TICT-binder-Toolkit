# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [1.0.0] - 2025-02-05

### Added
- 完整的模块化架构重构
- 核心包 `tict_toolkit` 包含5个主要模块：
  - `filtering/` - AF3和Boltz2筛选功能
  - `analysis/` - 界面残基、近邻残基、亲和力分析
  - `mutation/` - 突变序列生成
  - `yaml_generator/` - YAML文件生成
  - `utils/` - CIF解析、PyMOL工具、文件操作
- 5个命令行接口脚本：
  - `filter_binders.py` - 筛选binder
  - `analyze_residues.py` - 分析残基
  - `generate_mutations.py` - 生成突变
  - `generate_yaml.py` - 生成YAML
  - `analyze_results.py` - 分析结果
- 完整的并行处理支持，包含进度显示和统计信息
- 完善的文档体系（8个文档文件）
- 单元测试和集成测试框架
- CI/CD自动化流程（GitHub Actions）
- 版本标签 v1.0.0

### Changed
- 从分散的脚本重构为模块化架构
- 统一命名规范（移除日期和版本号）
- 改进的错误处理和日志输出
- 增强的并行处理性能

### Fixed
- Windows控制台编码问题
- 缺失的配置常量
- 导入错误

### Deprecated
- 所有旧脚本已移动到 `archive/` 目录
- 旧脚本不再维护，建议使用新的命令行接口

### Security
- 添加了 `.gitignore` 排除敏感文件
- 改进了文件路径处理的安全性

## [Unreleased]

### Planned
- 更多测试用例
- 性能优化
- 扩展功能支持

