# G5 共识第二批：独立仿射定位夹具

`affine_cases.json` 固定 44 个输入、完整候选及分数；摘要：`5f8fe8e09ac082b24241683b96048e5b3663b142f58d342ce0fd2dd5a18805c5`。

期望由 `scripts/g5_consensus_mapping_oracle.py` 独立枚举所有参考区间和 edit path 得到，不调用生产 DP/回溯。包含 8 个指定例和 seed=510042 的 36 个随机例，覆盖线性/环状、N、正反向、最优/近最优、重复 gap。参数是短合成测试 override，生产最小配对长度仍为 50。

测试另外枚举 A/C/N 的全部 3 nt 参考、2 nt query 和两种拓扑，共 486 个输入组合，逐一比较完整方向/位置/span/操作/分数；没有通过裁掉候选使两方一致。初批的 `g5_consensus` 13 份输入保持不变。

复现：在项目根目录运行 `python -m scripts.freeze_g5_consensus_mapping_fixtures`。既有字节不同即拒绝重写，变更需记录契约修订。
