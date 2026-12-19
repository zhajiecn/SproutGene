# 独立本地 Primer3 引擎与对应源码

> Windows 0.3.0 请先查阅许可目录根部的 WINDOWS.md。下文的历史构建名称、macOS 路径和工具链仅用于对应平台或历史版本。

SproutGene 0.2.5 候选沿用标准输入／输出调用独立进程的方案，不加载 primer3-py 或 libprimer3 的 Python 绑定。
设计程序为 primer3_core 2.6.1；通用 Tm 程序为 primer3_seqtm 2.6.1+sgcli1；结构诊断为 ntthal。
引擎使用 GPLv3 或后续版本分发，原始源码各文件 GPLv2+／GPLv3+ 版权与许可保留。应用许可与其他组件分别处理。

本地交付同时提供 SproutGene-Primer3EngineSource-2.6.1-sgcli1-2195aae4461b-notice03 目录，内含完整固定官方源码、补丁、通用入口、构建脚本、协议、完整版权许可及实测构建记录。
其 REBUILD.md 说明脱离应用重建的方法；不依赖网络、Python Primer3 绑定或 SproutGene 业务源码。
请在分发应用时一并提供该源码目录及现有 Qt 对应源码材料，不能仅提供上游网页。
用户可以依适用 GPL 修改、再分发独立引擎，产品条款不能剥夺这些权利。

GUI 可在“工具 → 本地计算引擎 → Primer3 设置”选择并检测完整外部引擎目录；SDK 支持显式 engine_config 或 SPROUTGENE_PRIMER3_ENGINE。
引擎缺失、版本不符、损坏、超时或协议不完整时明确失败；不会隐式改回 Python 绑定或联网提交序列。

本轮仅验证本地 macOS arm64、当前 macOS 26.5.1 的 ad-hoc 应用；最低部署目标15.0、其他系统／CPU、Developer ID、公证及各真实发布渠道需分别验收。
技术迁移不自动完成整款软件的闭源销售条件。html2text 已于 0.2.4 移除；0.2.5 候选排除 GNU Readline。应用既有 GPL 声明、权利主体、数据条件、科学运行库和实际接收者材料分别见本轮发行条件记录；历史审查中的旧组件清单不能代替当前包实物。
