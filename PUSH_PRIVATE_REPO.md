# 推送私有仓库指南

由于仓库设置为私有，需要认证才能推送。有两种方式：

## 方式1：使用Personal Access Token (PAT) - 推荐

### 步骤1：创建Personal Access Token

1. 登录GitHub
2. 点击右上角头像 → **Settings**
3. 左侧菜单选择 **Developer settings**
4. 选择 **Personal access tokens** → **Tokens (classic)**
5. 点击 **Generate new token** → **Generate new token (classic)**
6. 填写信息：
   - **Note**: `TICT-binder-Toolkit push`
   - **Expiration**: 选择过期时间（建议90天或更长）
   - **Scopes**: 勾选 `repo`（完整仓库访问权限）
7. 点击 **Generate token**
8. **重要**：复制生成的token（只显示一次！）

### 步骤2：使用Token推送

在推送时，当提示输入密码时，使用Personal Access Token而不是GitHub密码。

```bash
# 推送代码（会提示输入用户名和密码）
git push -u origin master
# Username: YeyuSu
# Password: <粘贴你的Personal Access Token>
```

### 步骤3：保存凭据（可选，避免每次输入）

**Windows (Git Credential Manager):**
```bash
# 推送时会自动保存凭据
git push -u origin master
```

**或者手动配置：**
```bash
# 在URL中包含token（临时方法）
git remote set-url origin https://YOUR_TOKEN@github.com/YeyuSu/TICT-binder-Toolkit.git
git push -u origin master
# 推送后建议改回原URL
git remote set-url origin https://github.com/YeyuSu/TICT-binder-Toolkit.git
```

## 方式2：使用SSH密钥

### 步骤1：检查是否已有SSH密钥

```bash
ls ~/.ssh/id_rsa.pub
# 或 Windows PowerShell
Test-Path $env:USERPROFILE\.ssh\id_rsa.pub
```

### 步骤2：如果没有，生成SSH密钥

```bash
# Windows PowerShell
ssh-keygen -t ed25519 -C "your_email@example.com"
# 按Enter接受默认位置
# 可以设置密码或直接按Enter（不设置密码）
```

### 步骤3：添加SSH密钥到GitHub

1. 复制公钥内容：
```bash
# Windows PowerShell
Get-Content $env:USERPROFILE\.ssh\id_ed25519.pub
# 或
cat ~/.ssh/id_ed25519.pub
```

2. 在GitHub上添加密钥：
   - 登录GitHub → Settings → SSH and GPG keys
   - 点击 **New SSH key**
   - **Title**: `My Computer` 或任意名称
   - **Key**: 粘贴刚才复制的公钥
   - 点击 **Add SSH key**

### 步骤4：更改远程URL为SSH

```bash
git remote set-url origin git@github.com:YeyuSu/TICT-binder-Toolkit.git
```

### 步骤5：推送

```bash
git push -u origin master
```

## 推荐方案

**对于Windows用户，推荐使用方式1（Personal Access Token）**，因为：
- 设置简单
- Git Credential Manager会自动保存凭据
- 不需要配置SSH

## 推送命令总结

无论使用哪种方式，最终执行：

```bash
# 1. 推送代码
git push -u origin master

# 2. 推送标签
git push origin v1.0.0
```

## 故障排除

如果遇到问题：

1. **认证失败**：
   - 检查token是否有效
   - 确认token有`repo`权限
   - 检查仓库名称和用户名是否正确

2. **权限被拒绝**：
   - 确认你是仓库的所有者或有推送权限
   - 检查仓库是否真的存在

3. **连接超时**：
   - 检查网络连接
   - 如果在公司网络，可能需要配置代理

