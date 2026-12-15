# 修改历史提交作者信息

## 当前状态

✅ **Git配置已更新**：
- 用户名：`YeyuSu`
- 邮箱：`yeyusu@pku.edu.cn`

✅ **最新提交已使用新信息**：`7a9aa8f`

⚠️ **历史提交仍使用旧信息**：之前的提交显示为 `taoliupku <taoliu@bjmu.edu.cn>`

## 修改历史提交的方法

### 方法1：使用git filter-repo（推荐）

```bash
# 安装git-filter-repo（如果还没有）
pip install git-filter-repo

# 批量修改所有提交的作者信息
git filter-repo --name-callback 'return b"YeyuSu"' --email-callback 'return b"yeyusu@pku.edu.cn"'

# 强制推送（⚠️ 会重写历史）
git push --force origin master
```

### 方法2：使用git rebase（交互式）

```bash
# 修改最近N个提交（例如最近20个）
git rebase -i HEAD~20

# 在编辑器中，将需要修改的提交标记为 'edit'
# 保存并关闭

# 对每个标记为edit的提交执行：
git commit --amend --author="YeyuSu <yeyusu@pku.edu.cn>" --no-edit
git rebase --continue

# 强制推送
git push --force origin master
```

### 方法3：使用git filter-branch（不推荐，但兼容性好）

```bash
git filter-branch --env-filter '
OLD_EMAIL="taoliu@bjmu.edu.cn"
CORRECT_NAME="YeyuSu"
CORRECT_EMAIL="yeyusu@pku.edu.cn"

if [ "$GIT_COMMITTER_EMAIL" = "$OLD_EMAIL" ]
then
    export GIT_COMMITTER_NAME="$CORRECT_NAME"
    export GIT_COMMITTER_EMAIL="$CORRECT_EMAIL"
fi
if [ "$GIT_AUTHOR_EMAIL" = "$OLD_EMAIL" ]
then
    export GIT_AUTHOR_NAME="$CORRECT_NAME"
    export GIT_AUTHOR_EMAIL="$CORRECT_EMAIL"
fi
' --tag-name-filter cat -- --branches --tags

# 强制推送
git push --force origin master
```

## ⚠️ 重要警告

1. **会重写Git历史**：所有提交的SHA-1哈希值都会改变
2. **需要强制推送**：`git push --force` 会覆盖远程历史
3. **影响所有协作者**：如果有其他人克隆了仓库，他们需要重新克隆
4. **标签也会改变**：如果修改了标签指向的提交，标签也需要重新推送

## 推荐操作

### 选项A：只修改未来提交（简单，安全）

✅ **已完成**：Git配置已更新，未来所有提交都会使用新信息

### 选项B：修改所有历史提交（完整，但需要强制推送）

如果仓库是私有的且只有你一个人使用，可以安全地修改历史：

```bash
# 使用git filter-repo（最简单）
pip install git-filter-repo
git filter-repo --name-callback 'return b"YeyuSu"' --email-callback 'return b"yeyusu@pku.edu.cn"'
git push --force origin master

# 重新推送标签
git push --force origin v1.0.0
```

## 验证修改

修改后，检查提交历史：

```bash
# 查看所有提交的作者
git log --format="%an <%ae>" --all

# 应该全部显示为：YeyuSu <yeyusu@pku.edu.cn>
```

## 当前建议

由于仓库是私有的，建议：

1. **如果只有你使用**：可以修改历史，使用 `git filter-repo`
2. **如果未来可能有协作者**：建议保留历史，只修改未来提交

你想修改历史提交吗？

