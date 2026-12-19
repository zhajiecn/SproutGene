# SproutGene 第三方软件声明：Qt / PySide GUI 组件

> Windows 0.3.0 请先查阅许可目录根部的 WINDOWS.md。下文的历史构建名称、macOS 路径和工具链仅用于对应平台或历史版本。

本文件覆盖 Qt / PySide 图形界面组件。其他科学计算、文件读取、数据和打包组件的许可义务另见本目录相应材料。0.2.5 候选已移除 PyQt6、Primer3 Python 直接绑定、html2text 和 GNU Readline；独立 Primer3 引擎仍按其 GPL 许可提供完整源码。SproutGene 自有代码和文档采用 GPL-3.0-only。分发包含 Qt 组件的应用时，请同时核对下列组件的实际版本、许可及交付材料。

## 组件及许可

| 组件 | 版本 | 使用范围 | 本次选用的开源许可路径 |
|---|---|---|---|
| PySide6、PySide6 Essentials / Addons 中实际分发的绑定 | 6.11.1 | Python Qt 绑定和库支持代码 | 对允许该选项的实际文件选用 LGPL-3.0-only；个别 BSD、Apache 等文件保留原许可 |
| Shiboken6 runtime 及实际分发的支持代码 | 6.11.1 | Python 与 C++ 对象交互 | 对允许该选项的实际文件选用 LGPL-3.0-only；其他文件依其原许可 |
| QtBase 中实际分发的 Qt 模块和平台插件 | 6.11.1 | QtCore、QtGui、QtWidgets 及最终清单中的相关组件 | 对允许该选项的实际文件选用 LGPL-3.0-only；内嵌第三方组件保留原许可 |
| QtSvg 中实际分发的 QtSvg 库及 SVG 插件 | 6.11.1 | SVG 生成、渲染和相关插件 | LGPL-3.0-only，另含 XSVG 的 HPND-sell-variant 通知 |
| QtImageFormats 的 ICNS 插件 | 6.11.1 | macOS 图标格式读取 | LGPL-3.0-only；完整上游模块源码及通知随源码材料提供 |

版权所有：The Qt Company Ltd. 及上游源码中列明的其他贡献者。各文件的原版权、授权选项和第三方声明完整保留在对应源码及 `upstream_notices/`。商标及品牌权利不因开源许可自动授予。

完整许可原文随本材料提供：`LGPL-3.0-only.txt`、其引用的 `GPL-3.0-only.txt`，以及适用文件的 `BSD-3-Clause.txt`、`Apache-2.0.txt` 和上游其他原文。`GPL-2.0-only.txt` 与 `Qt-GPL-exception-1.0.txt` 用于保留上游相关材料；它们的存在不表示所有库必须同时按全部许可分发，也不把生成器工具的例外自动扩展到业务程序。

本应用使用的 LGPL 库可以在该许可允许的条件下修改、替换和重新组合。许可不允许发行方禁止库修改，或禁止为调试这些修改所必要的逆向工程。库替换的实际操作、适用的构建和签名信息应与本发行的替换指南一并提供。遵循合适共享库机制时，LGPL 本身不因链接库而要求公开独立业务代码；本应用其他 GPL 依赖及既有 GPL 许可仍独立适用。

## 源码及构建材料

精确源码归档、版本、摘要、实际位置和测试修改在 `corresponding-source-manifest.json` 与 `corresponding-source-SHA256SUMS.txt` 中列明。官方固定版本原始来源：

- [PySide6 / Shiboken6 6.11.1 完整源码归档](https://download.qt.io/official_releases/QtForPython/pyside6/PySide6-6.11.1-src/pyside-setup-everywhere-src-6.11.1.tar.xz)
- [QtBase 6.11.1 完整源码归档](https://download.qt.io/official_releases/qt/6.11/6.11.1/submodules/qtbase-everywhere-src-6.11.1.tar.xz)
- [QtSvg 6.11.1 完整源码归档](https://download.qt.io/official_releases/qt/6.11/6.11.1/submodules/qtsvg-everywhere-src-6.11.1.tar.xz)
- [QtImageFormats 6.11.1 完整源码归档](https://download.qt.io/official_releases/qt/6.11/6.11.1/submodules/qtimageformats-everywhere-src-6.11.1.tar.xz)

本地交付件的完整库源码位于应用同级 `SproutGene-QtCorrespondingSource-6.11.1/archives/`，提供 `SHA256SUMS.txt`、构建与替换说明。将应用复制或提供给接收者时，须同时提供整个源码交付目录；本机开发目录不是接收者下载地址。此处是本地发行材料路径，不表示已经上传或公开发布。

原始固定源码归档保留完整上游构建脚本、生成器、typesystem 及第三方来源。发行方实际使用的补丁、配置和需要的构建／安装信息不能只用上游首页或版本号替代。`source_build_record.md` 记录了接收者替换验收用修改库的构建；这些 marker 修改不会被混入正式原版应用。

## XSVG 归属

QtSvg 的 `qsvghandler.cpp` 中一部分弧线处理代码来源于 XSVG。版权所有 `Copyright 2002 USC/Information Sciences Institute`。适用 HPND-sell-variant；完整原通知见 `QtSvg-XSVG-LICENSE.txt`。归属依据为 QtSvg 6.11.1 源码中的 `src/svg/qt_attribution.json` 与 `LICENSE.XSVG.txt`，没有删改原版权声明。

## Qt 内嵌第三方材料

`upstream_notices/` 与 `upstream_notices_manifest.json` 按固定源码归档保留原许可文件及 `qt_attribution.json` 信息。它们是源码范围的通知集合，可能包括未进入本应用运行时的上游组件；**不能将该集合等同于最终实际分发模块清单**。最终发行物的实际组件以对应的包清单为准，新增模块须补齐其许可与对应源码。
