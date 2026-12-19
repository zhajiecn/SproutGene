# SproutGene 0.3.0 · Windows 11 x64 预览候选

适用普通用户账户，界面和离线帮助为中文。此构建未签名。仅使用可信来源的文件，在下载目录用 PowerShell 执行下列命令，逐项对照随附 SHA256SUMS.txt。摘要不符或安全软件拦截时停止运行，保留系统防护并记录提示。无需另装 Python、Qt 或管理员权限。

```powershell
Get-FileHash .\SproutGene-0.3.0-Windows-x64* -Algorithm SHA256
```

- **安装版**　运行 Setup.exe，默认安装到当前用户的 %LOCALAPPDATA%\Programs\SproutGene。按需选择桌面快捷方式和 .sgene 关联。在开始菜单启动。其他程序已是默认应用时可用“打开方式”。
- **免安装版**　解压完整 ZIP 到较短的新目录，保留 SproutGene.exe 和 _internal 的相对位置。免安装版仍可使用同一账户的设置和恢复记录。
- **升级与回退**　先另存项目副本到程序目录外并关闭全部窗口。0.3.0.1 可用 0.3.0.2 覆盖安装。如需退回，先在“设置 → 应用 → 已安装的应用”卸载，再使用保留且校验过的上一测试包和项目备份。ZIP 使用独立目录切换，避免混用文件。卸载后用户设置可能保留。

首次使用请用内置示例进行编辑、另存和重开。MAFFT、BLAST+ 及外部参考库需自行配置。Windows ARM、Windows 10 和其他可选工具组合未纳入本次支持范围。涉及真实项目时请先备份。

[普通问题反馈](https://github.com/zhajiecn/SproutGene/issues)请带上 README-Windows.txt 末尾的构建号、系统版本、缩放和公开示例复现步骤。不要上传私人路径或实验数据。[私下报告安全问题](../SECURITY.md) · [构建方法](windows-build.md) · [许可材料](../sproutgene/ui/license_assets/WINDOWS.md)
