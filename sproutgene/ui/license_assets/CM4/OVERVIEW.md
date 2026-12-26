# SproutGene 第三方许可与接收者材料总索引

本索引列出 SproutGene 使用的第三方组件与相关交付材料。SproutGene 自有代码和文档采用 GPL-3.0-only，第三方组件保留各自的版权、许可和免责条款。部分上游说明记录了较早的构建版本，分发二进制文件时请核对实际打包的版本和对应材料。

## 在应用中查看

- Mac 更新组件使用 Sparkle 2.11.1。搜索 Sparkle-2.11.1/LICENSE.txt 可查阅完整上游声明，含 bsdiff、sais-lite、Ed25519 和 SUSignatureVerifier。第三方材料包提供固定版本 SDK 和摘要。

- Qt / PySide / shiboken：第二项 Qt 通知、Qt 完整许可证和第三方通知；选用许可及替换边界见库替换指南。实际使用 LGPL 可选组件，动态链接本身不等于履约完成。
- Primer3：独立命令行引擎通知与完整 GPL 原文。引擎仍为 GPL 软件；独立进程和通用协议不自动决定主程序的法律性质，不能将其标作去 GPL 的引擎。
- HTML 导入：自研标准库文本转换；保留 MIT SnapGeneReader 来源、版权和完整许可。正式交付的生产依赖及包内实物须不含原 html2text 和旧 snapgene_reader 包。
- CM4 / THIRD_PARTY_NOTICES.md：当前 Python 包、嵌套科学库、编译输出和原生库的逐类说明；GeneralPackages、SourceNotices、PythonRuntime、PydanticCoreCrates、Rust 和 Pillow 保存完整原文。
- CM4 / Seqviz / LICENSE：Copyright (c) 2019 Lattice Automation，MIT。配色等改编及可视化参考保留归属，不将第三方表达视为全原创。
- CM4 / REBASE / NOTICE.md：Biopython 使用的历史 REBASE 数据及参考文献，REBASE 数据免费，不向用户收取该数据费用。
- CM4 / IndependentCodonData：独立统计的固定 CDS 数据来源、过滤范围和归属；含 CC BY 4.0、CC0 1.0 完整文本。并非将所有 NCBI 内容或提交者权利视作公有领域。
- QDarkStyle：代码 MIT，原始图片 CC BY 4.0；完整图片归属在 GeneralPackages / QDarkStyle-3.2.3 的 LICENSE.rst。
- CM4 / GNU_Scientific_Runtime.md：SciPy 所带 libgfortran、libgcc 和 libquadmath 的许可、准确源码对应和替换条件。前两者的 GCC Runtime Library Exception 3.1 不替代 libquadmath 的 LGPL 条件。

查看通知时，部分源文件名为 LICENSE、COPYING 或 AUTHORS，仍包含有效完整许可；不是只有 .txt 文件才需要保留。保守收集的上游构建、其他平台依赖通知不代表所有相应机器码均在本 macOS 包内。

## 应用同级交付目录

以下目录是核对二进制分发材料的参考清单。正式发布时应按实际构建核对版本和摘要，并随应用提供匹配的源码、补丁与许可。仅下载本仓库的源码不会获得整套二进制分发材料。

- SproutGene-QtCorrespondingSource-6.11.1/：固定 Qt / PySide / shiboken 源码归档、补丁、构建和替换说明、清单。
- SproutGene-Primer3EngineSource-2.6.1-sgcli1-2195aae4461b-notice03/：独立 GPL 引擎的完整源码、协议、补丁、构建和重建证据。源码交付边界不包含主程序自研代码。
- SproutGene-ThirdPartyMaterials-0.3.3/：此 CM4 原始通知树、未修改的 certifi 2026.7.22 完整 MPL 源码及交付清单。
- SproutGene-GNURuntimeSource-13.4.0-arm64-sonoma/：GCC 13.4.0 完整官方源码、与实际运行库对应的固定 Homebrew 配方和 Darwin 补丁、完整许可、构建及 libquadmath 替换说明。当前已确认官方 bottle 与实际运行库的 UUID 和全部 arm64 文件段一致；该新材料及替换验收仍在形成，须以最终交付清单和验收记录确认，不能把本索引当作已完成验证。

## 发布边界

本地候选验证不等于公开发布；旧正式包、迁移前 COLLECT 目录、测试输入、开发环境和审查备份不得混入新交付。GNU Readline 在 0.2.5 起要求生产实物、归档、动态依赖和真实工作负载均零依赖；普通文件的 readline() 方法属于不同概念。自研源文件、第三方源文件、公开数据和 GPL 独立引擎须分别标识，在软件著作权材料中不能把全部组件声明为原创。
