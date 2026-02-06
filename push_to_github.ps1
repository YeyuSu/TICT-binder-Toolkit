# GitHub推送脚本
# 使用方法：修改下面的YOUR_USERNAME为你的GitHub用户名，然后运行此脚本

param(
    [Parameter(Mandatory=$true)]
    [string]$GitHubUsername,
    
    [Parameter(Mandatory=$false)]
    [string]$RepositoryName = "TICT-binder-Toolkit"
)

$RepositoryUrl = "https://github.com/$GitHubUsername/$RepositoryName.git"

Write-Host "准备推送到: $RepositoryUrl" -ForegroundColor Green

# 检查是否已有远程仓库
$existingRemote = git remote get-url origin 2>$null
if ($existingRemote) {
    Write-Host "检测到现有远程仓库: $existingRemote" -ForegroundColor Yellow
    $confirm = Read-Host "是否要更新为新的URL? (y/n)"
    if ($confirm -eq 'y') {
        git remote set-url origin $RepositoryUrl
    }
} else {
    Write-Host "添加远程仓库..." -ForegroundColor Green
    git remote add origin $RepositoryUrl
}

# 推送代码
Write-Host "推送代码到master分支..." -ForegroundColor Green
git push -u origin master

if ($LASTEXITCODE -eq 0) {
    Write-Host "代码推送成功!" -ForegroundColor Green
    
    # 推送标签
    Write-Host "推送标签..." -ForegroundColor Green
    git push origin v1.0.0
    
    if ($LASTEXITCODE -eq 0) {
        Write-Host "标签推送成功!" -ForegroundColor Green
        Write-Host "`n完成! 请访问 https://github.com/$GitHubUsername/$RepositoryName 查看你的仓库" -ForegroundColor Cyan
    } else {
        Write-Host "标签推送失败，请检查错误信息" -ForegroundColor Red
    }
} else {
    Write-Host "代码推送失败，请检查:" -ForegroundColor Red
    Write-Host "1. 仓库URL是否正确" -ForegroundColor Yellow
    Write-Host "2. 是否已在GitHub上创建了仓库" -ForegroundColor Yellow
    Write-Host "3. 是否有推送权限" -ForegroundColor Yellow
    Write-Host "4. 如果使用HTTPS，可能需要输入用户名和Personal Access Token" -ForegroundColor Yellow
}

