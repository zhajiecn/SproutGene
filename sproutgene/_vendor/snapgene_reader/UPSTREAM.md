# 内部维护的 SnapGeneReader

固定来源：官方 PyPI 的 SnapGeneReader 0.1.23。上游为 Edinburgh Genome Foundry，采用 MIT；完整版权和许可原文在同目录 LICENSE，未改写。

- wheel：`ade3204a19743efc99291de1fd8692c9d6b2881aaebc96eac81f12dfbf90a1f2`
- sdist：`ab146f29008ab7f44f5a5e413677cfddbf0c609503db81aa9cbf0c18406aa70c`
- 原 `snapgene_reader.py`：`d9fb32db7560ef99189af56822ffeec6fa5bad910c3ce015d671d1dd93206c19`
- 原 `__init__.py`：`9f926efa8c0d4fe1cb396bcc5f7eee8275ae5eb68736fc2b2b9a19f8675be2a3`
- 原 `version.py`：`d1bc9e98eea7e960afe35bbdbc11b6008b0e9156f12efa24ee9bafc32f0485f5`
- LICENSE：`5fed60d838c9d7b3b510f38fcb5a25265ae594cee3eeada2094fdd44cb908c36`

`__init__.py`、`version.py` 保留上游内容；主读取文件是 MIT 代码的维护版本。`_import_source.py` 为本项目新增的输入限制、字段转换接入与导入来源记录。文本转换核心 `sproutgene/core/html_text.py` 由项目独立编写，只依赖 Python 标准库。维护标识为 `sg1`，不冒充一个上游新版本，也不提供原 `snapgene_reader` 顶层命名空间。

固定归档、逐文件及旧包核对证据见 `docs/html_text_migration/provenance/`。旧 html2text 实现未用于取材；它只在保留的旧环境中作公开 API 黑盒对照，未进入新维护读取器。
