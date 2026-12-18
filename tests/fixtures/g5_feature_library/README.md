# G5 第一批规范夹具

所有序列、名称及来源是合成工程数据；“promoter”“CDS”等仅为测试类型，不说明真实生物学功能。库 schema/version/revision 为冻结方案，不是已安装的产品 API。

- `library_valid.json`：普通手动模板的完整字段示例。
- `library_negative_source.json`：原 DNA 的负链 `ACGGTT` 保存为生物学方向 `AACCGT`，来源链为 -1，匹配结果不能再乘来源链。
- `acceptance_cases.json`：17 个精确匹配参考、12 个非法搜索输入、12 个非法库模型变换，以及 22 项后续产品验收场景。未来场景仍标 pending，不作为已运行的模板库功能测试。

匹配 expected 是固定坐标，由验证脚本使用独立逐碱基/环状模运算参考与既有 search_dna_sequence 核对。回文的 +1 是现有搜索用于去重的代表值，新增注释必须另行明确方向。
