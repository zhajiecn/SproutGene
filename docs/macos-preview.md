# 构建 macOS 本地预览版

本文供开发者在 Apple Silicon Mac 上制作本地测试镜像。公开版本请查看 [GitHub Releases](https://github.com/zhajiecn/SproutGene/releases)。标有 “Source only” 的版本仅提供源码，没有可双击安装的应用。

先按 [中文启动说明](../README_zh-CN.md) 创建环境、构建本地组件并通过测试。在仓库根目录执行下列命令。

此处构建供离线手动安装。带 Sparkle 的构建与签名发布请按[更新操作手册](macos-updates.md)操作。

## 1. 应用

仓库中已有可用的图标和安装背景。需要调整时，编辑 [图标矢量源文件](../assets/macos/SproutGene.svg) 和 [资源生成脚本](../scripts/build_macos_assets.py)，运行 `python scripts/build_macos_assets.py`。检查生成的资源再构建。

```sh
python scripts/build.py
python scripts/validate_macos_bundle.py --manual .local/build/dist/SproutGene.app --report .local/bundle_validation.json
```

构建脚本要求输出目录为空。重新构建可使用新的检出目录，或通过 `--distpath`、`--workpath` 指定新的独立路径并同步修改后续命令。保留验证报告中的错误信息，分享前检查本机路径。

## 2. 拖放式安装镜像

使用单独的虚拟环境安装磁盘镜像工具，避免把它们带入应用。每次使用新的输出文件名。

```sh
python -m venv .local/dmg-env
.local/dmg-env/bin/python -m pip install -r scripts/requirements-dmg.txt
.local/dmg-env/bin/python scripts/build_macos_dmg.py --manual --output .local/SproutGene-preview.dmg
```

脚本先检查 APP 的签名完整性，再创建只读压缩镜像。挂载后检查应用、指向 /Applications 的快捷方式、Finder 图标位置及镜像内的签名完整性。通过后输出 SHA-256。脚本不处理 Developer ID 签名、公证、发布或系统安装。

## 3. 本地核验

1. 挂载镜像，确认窗口完整显示应用和目标文件夹。把应用复制到空的测试目录，推出镜像。
2. 从复制出的应用打开内置教学示例。检查图谱、序列视图、离线帮助、许可页面。另存为含中文和空格的项目名，关闭后重新打开，再导出图谱。
3. 记录 macOS 版本、芯片、源码提交及校验结果。不要在反馈中包含姓名、绝对路径、密钥或私人序列。

本地签名完整性检查无法证明 Apple 已公证。对外分发前，另行确认授权、第三方材料、实际签名身份、公证状态和干净系统的安装测试。
