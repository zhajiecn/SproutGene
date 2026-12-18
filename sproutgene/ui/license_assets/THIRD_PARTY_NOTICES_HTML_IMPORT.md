# SproutGene 0.2.4：DNA 读取与文本转换来源

当前读取入口是应用统一的 `sproutgene.io.load`。内部维护的 SnapGeneReader 取自官方 PyPI **0.1.23**，采用 MIT。版权所有 ©2017、2020 Isaac Luo, Cai Lab, Edinburgh Genome Foundry, University of Edinburgh。完整原版权、许可和免责原文见本目录 `SnapGeneReader/LICENSE`，分发时保留。

维护读取器属于 MIT 第三方代码，不能把它整体作为 SproutGene 原创代码申报。原模块 SHA256、固定 wheel/sdist 来源及变更在 `SnapGeneReader/UPSTREAM.md`、`CHANGES.md`。新增的转换接入及来源记录、独立 `sproutgene/core/html_text.py` 由本项目编写；转换核心只调用 Python 标准库 HTMLParser、实体表等，不复制旧 GPL 转换器。标准库的 Python 许可保留在 `SnapGeneReader/PYTHON-LICENSE.txt`。

新运行环境及0.2.4应用不安装/包含原 `html2text` 或顶层 `snapgene_reader` 包，亦不回退调用。旧0.2.3及更早的审查、Qt和Primer3说明属于当时验收材料，其提及 html2text 不表示当前包仍携带该代码。完整原 GPL 组件留在隔离历史对照环境和可回滚旧应用中，这些历史目录不属于新应用交付。

读取器还依赖 Biopython 和 xmltodict，各自许可仍须保留和处理；本变更不替代其他第三方通知。导入不执行原HTML/脚本或联网访问链接，原富文本及转换信息在项目来源记录中保留。

此次仅关闭 html2text 的技术依赖事项。应用现有 GPL 声明、贡献者权利、Readline 以及 Qt/Primer3 等组件的发行条件分别处理，**本文件不将整个软件改为专有闭源产品，也不作整款软件已获销售授权的声明**。申请材料应区分自研部分与取得 MIT 授权的维护读取器，并按实际权利链确定申报范围。
