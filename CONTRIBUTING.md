# 贡献指南

感谢您对TICT-binder-Toolkit项目的关注！我们欢迎所有形式的贡献。

## 开发环境设置

### 1. 克隆仓库

```bash
git clone https://github.com/yourusername/TICT-binder-Toolkit.git
cd TICT-binder-Toolkit
```

### 2. 创建虚拟环境

```bash
python -m venv venv
source venv/bin/activate  # Linux/macOS
# 或
venv\Scripts\activate  # Windows
```

### 3. 安装依赖

```bash
pip install -r requirements.txt
pip install -e .  # 以开发模式安装
```

### 4. 安装开发依赖

```bash
pip install pytest pytest-cov flake8 pylint black mypy
```

## 开发流程

### 1. 创建功能分支

```bash
git checkout -b feature/your-feature-name
```

### 2. 编写代码

- 遵循项目的代码规范
- 添加适当的文档字符串
- 编写单元测试

### 3. 运行测试

```bash
# 运行所有测试
pytest tests/ -v

# 运行特定测试
pytest tests/test_config.py -v

# 生成覆盖率报告
pytest tests/ --cov=tict_toolkit --cov-report=html
```

### 4. 代码检查

```bash
# 运行flake8
flake8 tict_toolkit/ scripts/ tests/

# 运行pylint
pylint tict_toolkit/

# 格式化代码（black）
black tict_toolkit/ scripts/ tests/
```

### 5. 提交更改

```bash
git add .
git commit -m "feat: Add new feature"
```

### 6. 推送并创建Pull Request

```bash
git push origin feature/your-feature-name
```

## 代码规范

### 命名规范

- **函数和变量**: `snake_case`
- **类**: `PascalCase`
- **常量**: `UPPER_SNAKE_CASE`

### 文档字符串

所有公共函数和类都应该有文档字符串：

```python
def function_name(param1: str, param2: int) -> bool:
    """
    Brief description of the function.
    
    Args:
        param1: Description of param1
        param2: Description of param2
        
    Returns:
        Description of return value
    """
    pass
```

### 类型提示

尽可能使用类型提示：

```python
from typing import List, Dict, Optional

def process_data(data: List[Dict[str, any]]) -> Optional[str]:
    pass
```

## 测试指南

### 单元测试

- 测试文件命名：`test_*.py`
- 测试类命名：`Test*`
- 测试函数命名：`test_*`

### 测试标记

使用pytest标记来分类测试：

```python
@pytest.mark.unit
def test_basic_function():
    pass

@pytest.mark.integration
def test_workflow():
    pass

@pytest.mark.requires_pymol
def test_pymol_function():
    pass
```

### 运行特定测试

```bash
# 只运行单元测试
pytest -m unit

# 排除需要PyMOL的测试
pytest -m "not requires_pymol"
```

## Pull Request流程

1. **Fork仓库**
2. **创建功能分支**
3. **编写代码和测试**
4. **确保所有测试通过**
5. **更新文档**
6. **创建Pull Request**

### PR检查清单

- [ ] 代码遵循项目规范
- [ ] 所有测试通过
- [ ] 添加了适当的测试
- [ ] 更新了相关文档
- [ ] 提交信息清晰

## 报告问题

### Bug报告

请在GitHub Issues中报告bug，包括：

- 问题描述
- 重现步骤
- 预期行为
- 实际行为
- 环境信息（Python版本、操作系统等）

### 功能请求

欢迎提出功能请求！请描述：

- 功能需求
- 使用场景
- 可能的实现方案

## 许可证

贡献的代码将使用与项目相同的MIT许可证。

## 联系方式

如有问题，请通过以下方式联系：

- GitHub Issues
- Pull Request评论

感谢您的贡献！

