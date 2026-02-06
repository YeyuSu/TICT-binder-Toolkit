# GitHub推送指南

## 步骤1：在GitHub上创建仓库

1. 登录GitHub
2. 点击右上角的 "+" 按钮，选择 "New repository"
3. 填写仓库信息：
   - **Repository name**: `TICT-binder-Toolkit`
   - **Description**: `A toolkit for protein binder design, filtering, and analysis`
   - **Visibility**: Public 或 Private（根据你的选择）
   - **不要**勾选 "Initialize this repository with a README"（因为我们已经有了）
4. 点击 "Create repository"

## 步骤2：添加远程仓库并推送

### 方法1：使用HTTPS（推荐）

```bash
# 添加远程仓库（替换YOUR_USERNAME为你的GitHub用户名）
git remote add origin https://github.com/YOUR_USERNAME/TICT-binder-Toolkit.git

# 推送代码和标签
git push -u origin master
git push origin v1.0.0
```

### 方法2：使用SSH

```bash
# 添加远程仓库（替换YOUR_USERNAME为你的GitHub用户名）
git remote add origin git@github.com:YOUR_USERNAME/TICT-binder-Toolkit.git

# 推送代码和标签
git push -u origin master
git push origin v1.0.0
```

## 步骤3：验证推送

访问你的GitHub仓库页面，确认：
- ✅ 所有文件都已上传
- ✅ 提交历史完整
- ✅ v1.0.0标签存在
- ✅ README.md正确显示

## 注意事项

1. **首次推送**：如果使用HTTPS，GitHub可能会要求输入用户名和密码（或Personal Access Token）
2. **SSH密钥**：如果使用SSH，确保已配置SSH密钥
3. **分支名称**：如果GitHub默认分支是`main`而不是`master`，可能需要：
   ```bash
   git branch -M main
   git push -u origin main
   ```

## 推送后

推送成功后，GitHub Actions会自动运行：
- ✅ 测试工作流
- ✅ 代码检查工作流
- ✅ 安全分析工作流

你可以在仓库的 "Actions" 标签页查看工作流运行状态。

