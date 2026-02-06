# 更新Git用户信息

## 当前配置

- **用户名**: `taoliupku`
- **邮箱**: `taoliu@bjmu.edu.cn`

## 更新方法

### 方法1：只更新当前仓库（推荐）

```bash
# 设置当前仓库的用户名
git config user.name "YeyuSu"

# 设置当前仓库的邮箱（使用你的GitHub邮箱）
git config user.email "your-email@example.com"
```

### 方法2：更新全局配置（影响所有仓库）

```bash
# 设置全局用户名
git config --global user.name "YeyuSu"

# 设置全局邮箱
git config --global user.email "your-email@example.com"
```

## 修改已推送的提交作者信息

如果已经推送的提交需要修改作者信息，需要重写历史：

### ⚠️ 警告：这会修改Git历史

```bash
# 1. 使用git filter-branch（不推荐，复杂）
# 或使用git rebase（推荐）

# 2. 使用git rebase修改最近的提交
git rebase -i HEAD~20  # 修改最近20个提交

# 在交互式rebase中，将需要修改的提交标记为 'edit'
# 然后对每个提交执行：
git commit --amend --author="YeyuSu <your-email@example.com>" --no-edit
git rebase --continue

# 3. 强制推送（⚠️ 危险操作）
git push --force origin master
```

### 更简单的方法：使用git filter-repo

```bash
# 安装git-filter-repo（如果还没有）
pip install git-filter-repo

# 批量修改所有提交的作者信息
git filter-repo --name-callback 'return b"YeyuSu"' --email-callback 'return b"your-email@example.com"'

# 强制推送
git push --force origin master
```

## 推荐操作

### 1. 更新配置（用于未来提交）

```bash
git config user.name "YeyuSu"
git config user.email "your-github-email@example.com"
```

### 2. 创建一个新的提交来验证

```bash
# 做一个小的修改
echo "# Updated by YeyuSu" >> README.md
git add README.md
git commit -m "chore: Update git user info"
git push origin master
```

### 3. 如果需要修改历史提交

- **如果仓库是私有的**：可以使用 `git filter-repo` 或 `git rebase` 修改
- **如果仓库是公开的**：建议保留历史，只修改未来提交

## 查看GitHub邮箱

1. 访问：https://github.com/settings/emails
2. 查看你的主要邮箱地址
3. 确保该邮箱已添加到Git配置中

## 验证配置

```bash
# 查看当前配置
git config user.name
git config user.email

# 查看最新提交的作者
git log --format="%an <%ae>" -1
```

