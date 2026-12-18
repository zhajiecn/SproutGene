# Contributing to SproutGene

Reports and pull requests are welcome in English or Chinese.
欢迎使用中文或英文提交问题和拉取请求。

## Before you start

- Search existing issues. For a substantial change, describe the use case
  and expected behaviour before starting a large patch.
- Use the [bug report](.github/ISSUE_TEMPLATE/bug_report.yml) or
  [feature request](.github/ISSUE_TEMPLATE/feature_request.yml) form in GitHub Issues.
  For suspected vulnerabilities or data exposure, follow [SECURITY.md](SECURITY.md).
- Reproduce problems with [test_plasmid.gb](test_plasmid.gb) or a built-in
  example. Project files can contain raw reads, annotations and editing history.
  Keep private data, credentials, user paths and unreviewed logs out of Git.

## Develop locally

Follow the [English setup](README.md) or [中文启动说明](README_zh-CN.md)
in a clean checkout. Create a topic branch from `main`. Use Python 3.11
and the versions in [requirements.txt](requirements.txt).

- Application logic lives in `sproutgene/core/`, the Qt interface in
  `sproutgene/ui/`, and the public Python exports in `sproutgene/__init__.py`.
- Keep UI text and offline help consistent. Update both READMEs when
  changing setup instructions. Describe user-visible changes in
  [CHANGELOG.md](CHANGELOG.md) under **Unreleased**.
- Add a regression test or explain how to verify the change manually.
  Use small synthetic fixtures. Document the origin and redistribution
  terms of any third-party data or code.

On macOS, after the local build steps, run the relevant tests first.
For example, to check the license viewer and then the full suite, run

```sh
QT_QPA_PLATFORM=offscreen QT_API=pyside6 python -m pytest -q tests/test_cm4_notice_access.py
QT_QPA_PLATFORM=offscreen QT_API=pyside6 python -m pytest -q -rs
git diff --check
```

Some tests require optional tools or data. Include skipped checks and their
reasons in your pull request. CI runs a smaller, portable subset on Linux
and Windows. A green portable job does not certify desktop support.

## Submit a pull request

Keep changes focused. Describe the problem, behaviour before and after,
and checks performed. Include a redacted screenshot for visible UI changes.
Review `git diff --cached` before committing. Do not include local builds,
installers, environment folders or signing materials.

You retain copyright in your contributions. By submitting original work
for inclusion, you agree to license it under [GPL-3.0-only](LICENSE) for
the main project, or the applicable license of a separately licensed
component. Only submit material you have permission to share. Preserve
existing attribution and license notices. See the [component index](sproutgene/ui/license_assets/CM4/OVERVIEW.md).
