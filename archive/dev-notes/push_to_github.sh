#!/bin/bash
# GitHub推送脚本
# 使用方法：修改下面的YOUR_USERNAME为你的GitHub用户名，然后运行此脚本
# chmod +x push_to_github.sh
# ./push_to_github.sh YOUR_USERNAME

if [ -z "$1" ]; then
    echo "使用方法: ./push_to_github.sh YOUR_GITHUB_USERNAME [REPOSITORY_NAME]"
    echo "示例: ./push_to_github.sh myusername"
    exit 1
fi

GITHUB_USERNAME=$1
REPOSITORY_NAME=${2:-"TICT-binder-Toolkit"}
REPOSITORY_URL="https://github.com/$GITHUB_USERNAME/$REPOSITORY_NAME.git"

echo "准备推送到: $REPOSITORY_URL"

# 检查是否已有远程仓库
if git remote get-url origin &>/dev/null; then
    EXISTING_URL=$(git remote get-url origin)
    echo "检测到现有远程仓库: $EXISTING_URL"
    read -p "是否要更新为新的URL? (y/n) " -n 1 -r
    echo
    if [[ $REPLY =~ ^[Yy]$ ]]; then
        git remote set-url origin "$REPOSITORY_URL"
    fi
else
    echo "添加远程仓库..."
    git remote add origin "$REPOSITORY_URL"
fi

# 推送代码
echo "推送代码到master分支..."
git push -u origin master

if [ $? -eq 0 ]; then
    echo "代码推送成功!"
    
    # 推送标签
    echo "推送标签..."
    git push origin v1.0.0
    
    if [ $? -eq 0 ]; then
        echo "标签推送成功!"
        echo ""
        echo "完成! 请访问 https://github.com/$GITHUB_USERNAME/$REPOSITORY_NAME 查看你的仓库"
    else
        echo "标签推送失败，请检查错误信息"
    fi
else
    echo "代码推送失败，请检查:"
    echo "1. 仓库URL是否正确"
    echo "2. 是否已在GitHub上创建了仓库"
    echo "3. 是否有推送权限"
    echo "4. 如果使用HTTPS，可能需要输入用户名和Personal Access Token"
fi

