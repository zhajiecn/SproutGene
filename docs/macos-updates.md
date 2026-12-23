# SproutGene Mac 更新与发布手册

适用于 GitHub 直接分发的 Apple Silicon Mac 预览版，最低 macOS 15。没有 Mac App Store 发布步骤。用户安装、离线迁移和恢复见[中文指南](install-macos-zh-CN.md)与[English guide](install-macos.md)。配置更新器的包提供可关闭的每日检查，安装需要用户确认。0.3.0 须手动迁移一次。首次带更新组件的预览版本为 0.3.1。

## 1. 发布前准备

- 从经过评审、测试、合并的干净提交构建，保存提交号。按 README 在 Apple Silicon Mac 上安装 Python 3.11、Xcode 命令行工具、固定依赖、Primer3 和原生模块。使用独立输出目录。仅需本地手动安装包时按[手动构建](macos-preview.md)操作。
- 以 sproutgene/__init__.py 的版本为准。同步 CITATION.cff、CHANGELOG、许可范围、帮助、隐私与安装说明，确认实际发布日期后再填 date-released。将经过测试的确切版本加入 validate_macos_bundle.py 的 DIAGNOSTICS，保留未知版本拒绝测试。版本须高于已发布版本，禁止覆盖同号附件。
- 从 [Sparkle 2.11.1](https://github.com/sparkle-project/Sparkle/releases/tag/2.11.1) 取 Sparkle-2.11.1.tar.xz，SHA-256 为 `d1ab0b72bb04127d1bc3c530a65521a69399149c772d18937e4b5a18a73ade98`。解压到新目录，保留链接。脚本另核对整个 framework、sign_update、许可文件。完整原文在应用许可搜索的 Sparkle-2.11.1/LICENSE.txt。升级 SDK 须重新审查通知、嵌套二进制、架构、签名和应用内更新。
- 变量 SDK 指向解压目录，ARCHIVE 指向上述原包，PRIOR 指向已核对的 0.3.0 第三方材料包，OUT 指向仓库外新建的工作目录。当前材料生成器只适用于本轮沿用的依赖组合。依赖、原生引擎或构建工具变化时，先更新对应源码、替换说明和许可审计。

## 2. 生产密钥

在受控发布 Mac 上单独建立 Sparkle 钥匙串账户 `cn.sproutgene.viewer.updates`。首次建钥和备份须由密钥保管人操作。用 SDK 内的 generate_keys 传入 `--account cn.sproutgene.viewer.updates` 创建，使用同一账户和 `-p` 仅取公钥。独立复核原始 32 字节的 SHA-256 指纹。仅将一行 Base64 公钥保存为 scripts/macos-release.pub，评审通过后合入构建提交。未配置公钥时默认拒绝生产构建和部署。

私钥只在发布机钥匙串使用。保管人通过 generate_keys 的 -x 将备份直接写入独立加密离线卷，卸载并分开保管解锁凭据。用隔离账户和 -f 恢复到测试钥匙串，核对公钥并对非发布样本试签、独立验签，记录时间、人员与指纹。禁止在仓库、参数、聊天、剪贴板、日志或 CI 保存私钥内容。恢复未通过前不启用频道。

## 3. 构建和附件

以下示例假定已激活应用构建环境并设置上一节变量。先执行完整测试和元数据校验。创建单独的发布工具环境，避免将发布依赖引入应用。

```sh
set -eu
python -m pytest -q -W error -rs tests
python -m venv "$OUT/release-env"
R="$OUT/release-env/bin/python"
"$R" -m pip install -r scripts/requirements-dmg.txt cryptography==49.0.0
"$R" scripts/check_macos_release.py
python scripts/build_macos_updater.py --sdk "$SDK" --output "$OUT/build"
APP="$OUT/build/dist/SproutGene.app"
python scripts/validate_macos_bundle.py "$APP" --report "$OUT/validation.json"
"$R" scripts/build_macos_dmg.py --app "$APP" --output "$OUT/assets/SproutGene-0.3.1-macOS-arm64.dmg"
"$R" scripts/package_macos_assets.py --assets "$OUT/assets" --previous "$PRIOR" --sparkle "$ARCHIVE"
(cd "$OUT/assets" && shasum -a 256 -c SHA256SUMS.txt)
```

预演时为上面四条构建、验证、制镜像和配套打包命令分别追加 `--test-public "$TEST_PUB"`。使用仓库外临时生成的 Ed25519 测试密钥对。公钥和私钥文件分别是 32 字节原始公钥、32 字节随机种子的 Base64，私钥文件权限 0600。预演包标记为 Rehearsal 并禁用真实更新连接。预演结束清理临时密钥。不得上传测试包。

构建器保留 SDK 嵌套签名，先签桥接库，最后重新签应用。预览版使用 ad hoc 签名，缺少 Developer ID 与 Apple 公证，保持系统保护开启并如实说明风险。镜像制作后重新挂载验证，检查包标识、签名、配置和许可。若以后调整系统签名、公证或装订流程，先完成全部变更，再重做附件、摘要和 Sparkle 签名。

## 4. 签名与部署

1. 核对四份附件，手动检查应用内升级、离线启动、取消、恢复和回退。确认发布许可后从同一提交创建 v0.3.1 预发布，上传 DMG、Source.tar.gz、ThirdPartyMaterials.tar.gz 和 SHA256SUMS.txt。禁止夹带私钥、内部材料或项目数据。公开后重新匿名下载核对。
2. 在 OUT/notes.txt 写入不超过 1200 字的中文纯文本说明，不含链接和 HTML。按 [Sparkle 发布指南](https://sparkle-project.org/documentation/publishing/) 使用固定工具依次签署 DMG 和最终 XML。生产签名前程序通过匿名 HTTPS 复核四份公开附件。安装包已发布而订阅未更新期间保留手动安装入口。

```sh
"$R" scripts/release_macos_update.py sign --assets "$OUT/assets" --sdk "$SDK" --notes "$OUT/notes.txt" --xml "$OUT/appcast.xml"
"$R" scripts/release_macos_update.py verify --assets "$OUT/assets" --xml "$OUT/appcast.xml"
"$R" scripts/release_macos_update.py stage --xml "$OUT/appcast.xml" --pages "$OUT/site" --first
```

预演时 sign 追加 `--test-public "$TEST_PUB" --test-key "$TEST_KEY"`，verify 追加 `--test-public "$TEST_PUB"`，stage 追加 `--test-public "$TEST_PUB" --assets "$OUT/assets"`。预演跳过公网步骤，输出仅供内部检查。

3. 按 [GitHub Pages 工作流指南](https://docs.github.com/en/pages/getting-started-with-github-pages/using-custom-workflows-with-github-pages) 在仓库将 Pages 来源设为 GitHub Actions。确认没有其他站点内容会被覆盖。配置 github-pages 环境仅允许 main、设受信审批人，保护工作流和公钥文件的变更。检查分支与审批限制确已启用。首次建站才使用 --first，且旧地址须明确返回 404。以后移除此参数。保存前一份有效的 XML 快照与哈希。
4. 确认 site 下仅有 updates/macos/arm64/preview/appcast.xml。仅在准许上线后从 main 手动触发 macOS update feed。xml_base64 填写签名 XML 的单行 Base64，首次按需选择 initialize。工作流只用公钥，检查主仓库、版本、身份、附件、原有频道与目标站点，串行部署。CI 不接收密钥文件或仓库目录作为站点。PR 只用内存测试密钥。
5. 部署后自动匿名复查。发布 Mac 再运行下方命令。若缓存未刷新，暂停公告、等待后重新验证。首发、24 小时和 72 小时分别记录版本、SHA-256、下载结果、安装及反馈，不记录下载重定向参数。

```sh
"$R" scripts/release_macos_update.py online --xml "$OUT/appcast.xml"
```

## 5. 应急处置

- 订阅或下载校验失败时停止部署，保留旧版和证据，检查版本、标签、附件、重定向和缓存。不得关闭验签。修改一个字节也要重新验证并重签受影响的内容。
- 若发现严重缺陷，停止推送并通知用户取消更新。常规工作流拒绝同号替换和降级。紧急撤回需经独立审批，用受保护的站点恢复流程回放已验证的安全快照，重新比对线上字节。已下载或安装的版本不会被自动撤回，尽快发更高版本修复。
- 不能启动时备份项目、设置、会话目录，手动恢复已验证的旧 DMG，只替换应用。用项目副本确认兼容性。
- 私钥遗失时暂停签名，按离线备份流程恢复并核对。若疑似泄露，暂停站点发布并调查，禁止继续用旧密钥建立新信任。通过可信渠道发布安全公告和带新公钥的手动迁移包。
