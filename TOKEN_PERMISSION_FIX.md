# Token权限修复指南

## 问题

推送时遇到错误：
```
refusing to allow a Personal Access Token to create or update workflow `.github/workflows/codeql.yml` without `workflow` scope
```

这是因为你的Personal Access Token缺少`workflow`权限。

## 解决方案

### 方案1：更新Token权限（推荐）

1. 访问：https://github.com/settings/tokens
2. 找到你刚才创建的token（或创建新token）
3. 编辑token，在**Scopes**中勾选：
   - ✅ **`repo`** (完整仓库访问权限)
   - ✅ **`workflow`** (更新GitHub Actions工作流)
4. 保存更改
5. 使用新token重新推送

### 方案2：使用新Token推送

如果创建了新token，更新远程URL：

```bash
# 使用新token（替换YOUR_NEW_TOKEN）
git remote set-url origin https://YOUR_NEW_TOKEN@github.com/YeyuSu/TICT-binder-Toolkit.git

# 推送代码
git push -u origin master

# 推送后，改回普通URL（安全）
git remote set-url origin https://github.com/YeyuSu/TICT-binder-Toolkit.git
```

### 方案3：暂时移除工作流文件（临时方案）

如果暂时不需要CI/CD，可以先移除工作流文件：

```bash
# 移除工作流文件
git rm -r .github/workflows/

# 提交更改
git commit -m "chore: Temporarily remove workflows"

# 推送
git push -u origin master
```

**注意**：之后如果需要CI/CD，可以重新添加工作流文件。

## 当前状态

✅ **标签已成功推送**：v1.0.0标签已经在GitHub上
❌ **代码推送失败**：需要更新token权限

## 推荐操作

**推荐使用方案1**：更新现有token的权限，这样既安全又能保留所有功能。

更新token权限后，执行：

```bash
git remote set-url origin https://YOUR_UPDATED_TOKEN@github.com/YeyuSu/TICT-binder-Toolkit.git
git push -u origin master
git remote set-url origin https://github.com/YeyuSu/TICT-binder-Toolkit.git
```

