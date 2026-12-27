# SproutGene 0.3.3 for Windows x64

Windows 版本请优先使用本索引、Windows 目录中的许可文本及同版 Windows-ThirdPartyMaterials 归档。CM4 中保留的 macOS 路径、旧版本号与编译器信息仅描述当时的构建。自有代码和文档采用 GPL-3.0-only，第三方部分依各自条款。完整项目源码见同版 Windows-Source 归档，构建入口见 docs/windows-build.md。

* CPython 3.11.9 x64 和 Python 扩展的补充声明见 Windows。该目录按行规范化空白。依赖归档保留 wheel 内原文及来源。NumPy 与 SciPy 的 Windows 许可包含所附数值库的声明。时区数据采用 tzdata 2026.6。
* Qt 6.11.1 的 Core、Gui、Network、Widgets、Svg、插件，以及 PySide6 和 Shiboken 使用可替换的共享组件。许可文本见本目录 Qt 相关材料。匹配的 Qt Base、SVG、Image Formats 和 pyside-setup 源码见 Windows-ThirdPartyMaterials。可为修改和调试这些组件进行逆向工程。关闭程序后，在解压副本中将兼容的 Windows x64 组件放到 _internal/PySide6 和 _internal/shiboken6 同名位置，保留插件层级和 Python ABI。用 SproutGene.exe --qt-binding-check report.json 检查加载路径。失败时重新解压原包。可用本版源码和修改后的库重新打包。
* 独立 Primer3 程序、源码与补丁分别见 _internal/primer3_engine 和源码包中的 third_party/primer3_engine。Windows 编译器记录见 engine_manifest.json。GCC 运行库例外及 MinGW-w64 项目声明见 Windows。主程序使用独立进程调用这些程序。
* 微软运行库遵循原供应商条款。https://learn.microsoft.com/en-us/cpp/windows/redistributing-visual-cpp-files
* 安装器使用 Inno Setup 6.7.4。构建脚本记录工具和简体中文翻译的来源及 SHA-256。

For Windows use this index and the Windows directory alongside the component notices. The matching Windows source and materials archives include build instructions and source for the shared Qt and Python binding components. Modification, replacement and reverse engineering for debugging modifications to LGPL components are permitted. Work in a copy of the extracted ZIP, preserve the x64 ABI, plugin tree and relative paths under _internal/PySide6 and _internal/shiboken6, then run SproutGene.exe --qt-binding-check report.json. Restore a fresh copy if needed.

## Windows 更新组件

Windows 清单与交接程序使用 cryptography（Apache-2.0 OR BSD-3-Clause）、cffi 和 pycparser。具体版本和原始许可见安装包内 _internal 下各依赖的 dist-info 元数据与 licenses 文件。签名验证使用库提供的 Ed25519 接口。更新清单签名不代替 Authenticode 代码签名。
