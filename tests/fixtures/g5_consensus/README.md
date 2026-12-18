# G5 有参考 Sanger 共识：第一批冻结夹具

所有序列、Phred、峰图及 ABIF 文件均为**合成工程夹具**，不是实验测序记录。数据结构版本为 1。

| 文件 | 用途与边界 |
| --- | --- |
| `forward_synthetic.ab1`、`reverse_synthetic.ab1` | 手写 ABIF 目录/数据布局、净序列、Phred、PLOC 和处理通道；真实现有 parser 读取，原始 read 的质量及峰索引固定。不能证明真实仪器兼容性。 |
| `missing_quality_synthetic.ab1`、`missing_trace_synthetic.ab1` | 分别合法缺质量、合法缺峰图；不以默认值填充。 |
| `reads_plain.fasta` | 两条明确无质量的普通序列。 |
| `reads_example.json` | Read/Source/Trim/Trace 字段和原始数据；expected_placement 为夹具期望字段，不能写入生产 read。 |
| `bundle_example.json` | 内部 schema 1 证据归档示例。两个短 read 覆盖同一参考，中间 4 位双向、其余单向；全参考序列虽一致但不能判全区间双向支持，没有合成 Phred。 |
| `placement_cases.json` | 10 项手算精确位置，包括正/反、重复、回文、跨原点、整圈/复制圈去重及无命中；不覆盖新的 affine/near-best 生产 mapper。 |
| `column_cases.json` | 18 项手算碱基/质量/冲突/单源一票状态；参考字符故意为 T，不作为一票。 |
| `indel_cases.json` | 8 项手算事件支持规则，包括双向、单向、无 flanks、重复、冲突和缺质量；不提供真实 indel 定位引擎。 |
| `mapping_cases.json` | 6 项预给定比对行/原索引与编辑映射。M03 连续 C 的删除例只检验已选路径的坐标，不证明该 gap 唯一；生产流程需复核重复解释。 |
| `invalid_read_cases.json` | 16 个跨字段非法变换；规格检查器拒绝，不代表生产 typed loader 已实现。 |
| `acceptance_scenarios.json` | 26 项未来功能场景，均保留 pending_implementation。 |
| `fixture_manifest.json` | 13 个输入文件的 SHA-256，不含自身和 README。 |

可复现生成器 `scripts/freeze_g5_consensus_fixtures.py` 完全确定性；已存在但字节不一致时报错，不能覆写冻结期望。`scripts/validate_g5_consensus_baseline.py` 只核验规格表及现有 AB1/FASTA/`.sgene` 基础设施。修改参考规则须记录契约修订、原因与旧摘要，不能根据待验算法结果更改期望。

本批只有短合成序列覆盖索引、质量和冲突规则；生产默认最小 50 个明确配对列。对应保存 `.sgene` 是预设期望的 JSON 传输样例，不是新软件计算生成的共识，也不是原生验收。
