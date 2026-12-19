# Qt / PySide 库源码与替换指南

> Windows 0.3.0 请先查阅许可目录根部的 WINDOWS.md。下文的历史构建名称、macOS 路径和工具链仅用于对应平台或历史版本。

本指南适用于 SproutGene 0.2.5 候选沿用的 macOS arm64 PySide6 6.11.1 布局。下文提到的修改库原生验收是既有 Qt 迁移记录；本轮最终候选和接收者验收须另行记录，不能只凭旧验收关闭新发行。源码交付目录应与应用放在同一交付位置。当前包使用 ad-hoc 签名，没有 Developer ID、公证或 hardened runtime；未来若采用这些方式，需重新验证接收者替换并运行的能力。

## 精确源码与构建依据

`archives/` 包含完整、未修改的 PySide/Shiboken、QtBase、QtSvg 和 QtImageFormats 6.11.1 源码，`SHA256SUMS.txt` 给出官方核对摘要。QtCore、Gui、Widgets、Network、DBus 及多数平台插件属于 QtBase，SVG 属于 QtSvg，ICNS 属于 QtImageFormats。完整上游构建脚本、typesystem、生成器与第三方源码保留在这些归档中。

PySide 的实际 wheel 名称、摘要、版本和安装元数据，以及可读的 `_config.py` / Qt 构建信息应见 `wheel_build_metadata.json`。这些资料用于核对原版库来源；不承诺重建产物逐字节相同。构建工具、平台 SDK、Python 头文件、NumPy 头文件及编译选项也会影响 ABI。不要仅凭同一版本号认定任意库都兼容。

构建 QtBase 后再构建 QtSvg／QtImageFormats，使用相同 Qt 6.11.1、arm64 架构及 Release 配置，保留需要的 Cocoa 插件和依赖。PySide/Shiboken 的完整上游构建方法见归档内 `README.md`、`setup.py` 和 `build_scripts/`；完整重生成绑定需要相容的 libclang。仅修改 Shiboken runtime 时可以构建对应子目标，实际验收采用的步骤见 `source_build_record.md`。测试 marker patch 和日志放在 `acceptance_modifications/`，不混入正式未修改库。

## 独立布局

先正常退出应用，复制整个 `.app` 到自己的可写测试目录，保留原应用。Finder 显示包内容后，对应文件通常位于：

| 层次 | 包内位置 |
|---|---|
| PySide Python 库 | `Contents/Resources/PySide6/`（Frameworks 侧可能是 symlink） |
| PySide 原生扩展及 runtime | `Contents/Frameworks/PySide6/QtCore.abi3.so` 等、`libpyside6.abi3.6.11.dylib` |
| Shiboken Python 与扩展/runtime | `Contents/Resources/shiboken6/`、`Contents/Frameworks/shiboken6/` |
| Qt 框架 | `Contents/Frameworks/PySide6/Qt/lib/Qt*.framework/Versions/A/Qt*` |
| Qt 插件 | `Contents/Frameworks/PySide6/Qt/plugins/` |

实际路径应以 `runtime_binding.json` 和最终包清单为准。只替换物理目标文件一次，保留包内 symlink，避免创建重复库。wheel 中实际 `.py` 文件独立保存在包外部，未被同名 PYZ 冻结副本覆盖；本轮修改外部 `PySide6.support.__init__` 后验证下次启动实际读取。

Shiboken 另有 11 个 Python helper（feature、signature 等）嵌在 runtime 的 ZIP 内，通过 `EmbeddableZipImporter` 加载，**不能靠往磁盘放同名文件假定覆盖**。修改这些 helper 应修改对应完整源码 `sources/shiboken6/shibokenmodule/files.dir/`，按原构建方法重建包含该 ZIP 的 `libshiboken6` 并替换动态库。完整源码和库替换路径一并提供；嵌入 helper 不在本应用的业务 PYZ 中。

## 替换兼容实现

把自行编译的接口兼容动态库或修改后的 Python 库放入相应位置。Qt 插件须与框架接口相容，不应拿 PyQt6 的 Qt 框架混入这套 PySide 库。必要时使用 macOS `install_name_tool` 保持原库的 `@rpath` install name，并删除指向开发 SDK 的绝对 RPATH，按原库布局添加 `@loader_path` 路径。构建产物不应从开发者本机环境查找依赖。

改动会使原签名失效。对自己的测试副本重新签署 ad-hoc 签名，不需要 SproutGene 私有证书：

```sh
codesign --force --deep --sign - '/自己可写目录/SproutGene.app'
codesign --verify --deep --strict --verbose=2 '/自己可写目录/SproutGene.app'
'/自己可写目录/SproutGene.app/Contents/MacOS/SproutGene' \
  --qt-binding-check '/自己可写目录/runtime_binding.json'
```

报告会列出实际加载的 PySide、Shiboken 和 Qt 映像路径。用实际应用继续打开测试项目、显示／SVG 导出、保存与重开，确认能运行修改实现；只通过签名或复制文件不算完成。`--qt-binding-check` 是隔离诊断，不读取真实偏好或项目。常规 GUI 仍需正常启动验收。

## macOS 辅助功能兼容桥

本应用有自有的 Cocoa 辅助功能运行时桥，避免已知 Qt 6.11.0–6.11.2 表格辅助功能崩溃；它不是改过的 Qt 本体。库替换不得绕过不相容布局直接加载桥。对于 ABI 相容的修改 QtSvg/Shiboken 库，本轮保留该桥并实际验证。若修改 Qt 的相关内部布局，应使用对应上游修复或相容桥，并重新验证表格、过滤、选择及辅助功能。桥源码与说明随对应构建／安装资料提供；不要求取得业务源码或私有证书。

## 使用条款与尚未交付的平台

接收者对适用 LGPL 库拥有许可所授予的修改、替换和调试权利。不得以应用条款禁止为调试这些库修改所必要的逆向工程。此说明不改变 SproutGene 当前本体 GPL 声明。独立 Primer3 引擎与 GNU 科学运行库分别适用其通知、源码及其他交付条件；html2text 已移除，不能继续将其列为当前运行依赖。科学库替换材料另见 CM4 对应说明，Qt 的既有替换验收不自动覆盖科学库。

目前这里只验证本机 macOS arm64 ad-hoc 包；Windows、Linux、商店渠道、Developer ID、公证和 hardened runtime 不自动沿用该结论。修改私有签名／安全要求或发布渠道后，必须重新核对替换机制及适用安装信息。

依据：[Qt 的 LGPL 条件](https://www.qt.io/development/open-source-lgpl-obligations)、随材料提供的 LGPLv3 §4 与 GPLv3 原文。
