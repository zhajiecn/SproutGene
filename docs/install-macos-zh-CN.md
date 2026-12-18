# 安装 SproutGene 0.2.6 公开预览版

[English](install-macos.md) · [中文主页](../README_zh-CN.md)

**适用范围**　Apple Silicon Mac，最低构建目标为 macOS 15.0。点击  → 关于本机，检查芯片和系统版本。桌面界面、离线帮助为中文。DMG 已包含 Python。请先备份已有项目，只用副本试用。

**安全说明**　应用使用本地临时签名，未使用 Apple Developer ID 签名，也未经 Apple 公证。macOS 可能阻止打开。单位设备可能受管理，请以 IT 政策为准。本次实测使用 Apple Silicon 和 macOS 26.5.1，测试机原有的 Gatekeeper 已关闭。尚未验证通过浏览器下载后在默认安全设置下首次打开的流程。请保持系统安全检查开启。

## 1. 下载并校验

打开 [v0.2.6 版本页](https://github.com/zhajiecn/SproutGene/releases/tag/v0.2.6)，确认仓库是 `zhajiecn/SproutGene`。展开 **Assets**，选择 **SproutGene-0.2.6-macOS-arm64.dmg**。文件名以 Source 开头的下载项是源码。第三方材料包供查看组件来源与许可证。

如果文件在“下载”中，打开“终端”运行以下两行。

```sh
cd ~/Downloads
shasum -a 256 SproutGene-0.2.6-macOS-arm64.dmg
```

完整结果的前 64 个字符应与版本页及下方一致。

```text
14773d4bd2c7b377fe2cc295945d8e0f2156d77e5ee640d8b3d677068a35fd2d
```

摘要只能校验文件是否一致。如不一致，请停止安装，核对下载地址与文件名，再从官方页面重新下载。

## 2. 拖放安装与首次打开

![0.2.6 安装镜像中的 SproutGene 与应用程序快捷方式](images/install-0.2.6.jpg)

1. 双击 DMG，将左侧 **SproutGene** 拖入右侧 **Applications（应用程序）**，也可复制应用并粘贴至“应用程序”。等待复制完成。
2. 在访达侧栏推出镜像。从“应用程序”双击 SproutGene。
3. 若只提示无法验证开发者或未经公证，先确认来源、完整摘要和你对本版的信任。首次尝试后，系统可能在“系统设置 → 隐私与安全性”显示针对 SproutGene 的“仍要打开”。仅在系统提供该选项且你接受风险时确认。详见 [Apple 支持](https://support.apple.com/zh-cn/102445)。
4. 若提示软件损坏、遭篡改或有恶意软件，请停止。如无可用选项，请联系 IT 或反馈问题。保留 Gatekeeper 和下载隔离标记。

## 3. 试用、更新与卸载

首次试用时，打开 **帮助 → 示例项目…**，点击 **建立示例副本…** 并保存。请在图谱和序列之间切换，另存为一个新项目，关闭并重新打开。退出软件后从“应用程序”再次启动。

![教学示例的图谱界面，供识别应用使用](images/map.png)

更新前请备份项目并退出旧版，保留可恢复的旧版本。确认新版本打开的是项目副本。卸载时退出应用，仅将“应用程序”中的 SproutGene.app 移入废纸篓。项目文件、偏好设置和备份请单独管理。

[普通问题](https://github.com/zhajiecn/SproutGene/issues)请附系统版本、芯片、提示原文与脱敏截图。安全或隐私问题请按[私密报告流程](../SECURITY.md)处理。
