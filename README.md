<img src="assets/macos/SproutGene.png" width="88" alt="SproutGene 图标" align="right">

# SproutGene（萌芽基因）

SproutGene 是一款基于 Python 和 PySide6 的桌面序列编辑与分析软件。可以在质粒图谱和序列视图之间同步查看选区、编辑注释、比较序列，并将项目保存为 `.sgene`。同一套核心功能也提供 Python 接口。

> **许可状态**　此源码目录保留 0.2.6 的[原许可](LICENSE)和[用户协议](USER_AGREEMENT.md)。自有代码的开源许可尚未确定。第三方组件保留各自的许可和版权声明，详见[第三方材料索引](sproutgene/ui/license_assets/CM4/OVERVIEW.md)。

**当前状态**　0.2.6 本地预览，适用于 Apple Silicon 和 macOS 15 及以上版本。本仓库尚未提供公开下载的安装包。

![使用内置教学样例查看图谱](docs/images/map.png)

[序列视图](docs/images/sequence.png) · [保存后重新打开项目](docs/images/saved.png) · [本地打包指南](docs/macos-preview.md)

## 安装本地预览版

已取得内部 DMG 的测试者可以打开镜像，将 SproutGene 拖入“应用程序”，推出镜像后从“应用程序”启动。更新前请退出旧版并备份项目。如需保留旧版，可先把预览版复制到单独的测试文件夹。

预览版使用本地签名，未完成 Apple 公证。若系统阻止打开，请记录提示并反馈给维护者，不要关闭系统安全检查。卸载时退出应用，将复制的 SproutGene.app 移到废纸篓，保留自行保存的项目文件。

## 从源码启动

以下命令适用于 Apple Silicon Mac、macOS 15 或更新版本。请先安装 Python 3.11 和 Xcode Command Line Tools，在仓库根目录执行命令。Apple Silicon 以外的平台尚未验证完整构建流程。

```sh
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python scripts/build_sanger_scores.py
python scripts/build_macos_accessibility_guard.py
python scripts/build_primer3_engine.py --work-dir .local/primer3-work --output-dir third_party/primer3_engine/runtime
python -m sproutgene.main
```

三个构建脚本分别生成 Sanger 计算库、macOS 界面兼容组件和独立 Primer3 引擎。首次构建完成后，再次启动只需激活虚拟环境并运行 `python -m sproutgene.main`。

Primer3 构建会校验[上游源码摘要](third_party/primer3_engine/upstream_source.json)，使用仓库内的压缩包和补丁。工作目录和输出目录必须是尚未创建的路径。已有引擎可在“工具 → 本地计算引擎 → Primer3 设置”中选择，SDK 可通过 `SPROUTGENE_PRIMER3_ENGINE` 指定目录。无需安装 `primer3-py`。

## 第一次使用

打开根目录的 [test_plasmid.gb](test_plasmid.gb)，在图谱上选择一段注释，切换到序列视图查看对应位置。也可以从“帮助 → 示例项目”另存示例副本。示例使用人工构造的教学数据。按 F1 可打开离线指南。

| 任务 | 入口与说明 |
| --- | --- |
| 文件与项目 | 读取 GenBank、FASTA 和 SnapGene `.dna`，后者仅支持导入。使用 `.sgene` 保存完整项目。 |
| 图谱与编辑 | [图谱显示和导出](sproutgene/ui/help_assets/map.md)、[坐标与翻译复制](sproutgene/ui/help_assets/selection.md)、[特征管理](sproutgene/ui/help_assets/features.md) |
| 序列分析 | 酶切分析、[片段组装](sproutgene/ui/help_assets/assembly.md)、[PCR 模拟](sproutgene/ui/help_assets/pcr.md)、虚拟凝胶、[密码子统计](sproutgene/ui/help_assets/codon.md) |
| 比对和读段 | 查看 Sanger 峰图、比对参考序列、审阅共识结果。多序列比对需单独安装 MAFFT。 |
| RNA-FISH 工作区 | 参见[用户指南](docs/fish_design/user_guide.md)。背景筛查需另行准备 BLAST+ 和本地参考数据库。 |

软件提供计算结果，实验有效性需独立验证。MAFFT 和 BLAST+ 可通过系统路径或对应界面指定。完整外部数据库没有随源码分发。

**隐私提示**　使用 DeepSeek 或 OpenAI 辅助功能时，用户输入、项目名称及部分注释和酶切摘要会发往所选服务。提交前请检查内容。详见[隐私与网络说明](sproutgene/ui/license_assets/Application/PRIVACY_NOTICE.md)。

## Python 示例

在仓库根目录和已激活的虚拟环境中运行以下示例。

```python
import sproutgene as sg

record = sg.load("test_plasmid.gb")
print(record.name, len(record), len(record.features))
# SGSyntheticDemo 2905 19
```

## 测试

完成本地组件构建后运行离屏测试。

```sh
QT_QPA_PLATFORM=offscreen QT_API=pyside6 python -m pytest -q -rs
```

- 测试使用合成样例及标明来源的公开数据。私人测序记录和实验质粒不在仓库内。
- 部分集成测试依赖 MAFFT、BLAST+ 或可选的外部 RNA 参考面板。缺少相应资源时，pytest 会报告跳过原因。面板的来源和校验值见[数据清单](docs/fish_design/references/human_high_abundance_sources.lock.json)。
- [GitHub Actions 配置](.github/workflows/ci.yml)在 macOS 上运行完整测试集，在 Linux 和 Windows 上运行可移植的协议测试。

## 构建 macOS 应用

完成上述源码构建后，在仓库根目录执行以下命令。默认输出目录为 `.local/build/dist`，应使用空目录进行构建。

```sh
python scripts/build.py
python scripts/validate_macos_bundle.py .local/build/dist/SproutGene.app --report .local/bundle_validation.json
```

构建结果供本地验证。应用内的第三方通知还涉及二进制分发所需的配套材料，源码目录未附带历史安装包和运行库交付目录。独立引擎的许可和源码说明见 [Primer3 NOTICE](third_party/primer3_engine/NOTICE.md)。
