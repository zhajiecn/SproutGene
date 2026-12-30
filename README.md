<img src="assets/macos/SproutGene.png" width="88" align="right" alt="SproutGene icon">

# SproutGene

**English** · [简体中文](README_zh-CN.md) · [Changelog](CHANGELOG.md) · [Contributing](CONTRIBUTING.md) · [Security](SECURITY.md)

[Releases](https://github.com/zhajiecn/SproutGene/releases) · [Report an issue](https://github.com/zhajiecn/SproutGene/issues) · [CI results](https://github.com/zhajiecn/SproutGene/actions/workflows/ci.yml)

SproutGene (萌芽基因) is a desktop sequence editor and Python library. Select a feature on a plasmid map to see the same region in the sequence, edit its annotation and save the project as a `.sgene` file.

**New in 0.3.4** — Open RNA and protein examples from the welcome page. Explore a linked protein from a DNA coding feature, or save an editable copy as a separate project. New RNA and protein projects require this Mac release. [Multiview guide in Chinese](docs/macos-multiview-zh-CN.md) · [Update guide](docs/macos-updates.md)

**0.3.4 · Public preview** · Apple Silicon · macOS 15.0 deployment target · [GPL-3.0-only](LICENSE)

[Download for macOS](https://github.com/zhajiecn/SproutGene/releases/tag/v0.3.4) · [Installation guide](docs/install-macos.md)

Choose **SproutGene-0.3.4-macOS-arm64.dmg** under Assets. The DMG includes Python. The app uses an ad-hoc signature and has no Apple Developer ID signature or notarization. macOS may block first launch. The interface and offline help are in Chinese. Source instructions follow below.

**New in 0.3.0** · Start from the welcome screen, search and sort features, or jump to a feature in the viewer. In the primer results table, resize columns, copy cells or rows and export selected or all rows to CSV.

![A synthetic example in SproutGene’s plasmid map view](docs/images/map.png)

[Sequence view](docs/images/sequence.png) · [Welcome screen](docs/images/welcome.png) · [Local macOS build guide (中文)](docs/macos-preview.md)

## Explore the editor

| Task | Where to start |
| --- | --- |
| Open a record | Import GenBank, FASTA or SnapGene `.dna` files. SnapGene files are read-only imports. Save your work in SproutGene’s `.sgene` format. |
| Inspect annotations | Switch between the [map](sproutgene/ui/help_assets/map.md) and [sequence selection](sproutgene/ui/help_assets/selection.md), then review [features](sproutgene/ui/help_assets/features.md). |
| Review results | Browse Sanger traces, alignments, consensus calls and virtual gels. MAFFT is optional for multiple alignment. |
| Find documentation | Press **F1** for offline help. The [RNA-FISH workspace guide](docs/fish_design/user_guide.md) describes its optional external resources. |

The full desktop build targets Apple Silicon Macs. Linux and Windows CI cover a subset of the code. External tools and full reference databases are not bundled. Computational results need independent validation.

## Run from source

Install Python 3.11 and Xcode Command Line Tools. From the root of a fresh checkout, run the following in Terminal.

```sh
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python scripts/build_sanger_scores.py
python scripts/build_macos_accessibility_guard.py
python scripts/build_primer3_engine.py --work-dir .local/primer3-work --output-dir third_party/primer3_engine/runtime
python -m sproutgene.main
```

The three build steps prepare the native scoring library, macOS accessibility guard and standalone Primer3 engine. The last script checks the [pinned archive](third_party/primer3_engine/upstream_source.json) and uses the included patches. Its work and output directories must be new. For later launches, activate `.venv` and run `python -m sproutgene.main`.

**First session.** Open [test_plasmid.gb](test_plasmid.gb), select an annotation on the map and switch to the sequence view. Save a copy as `.sgene` and reopen it. For more synthetic examples, choose **帮助 → 示例项目** (Help → Example Projects).

**Data privacy.** Optional DeepSeek and OpenAI requests can send your prompt, project name and selected metadata to the provider. Review the [privacy notice](sproutgene/ui/license_assets/Application/PRIVACY_NOTICE.md) before sharing any project information. Use synthetic examples in public issues.

## Read a record in Python

Run this example from the repository root with the virtual environment active.

```python
import sproutgene as sg

record = sg.load("test_plasmid.gb")
print(record.name, len(record), len(record.features))
# SGSyntheticDemo 2905 19
```

## Test and package

After building the local components, run the tests with Qt in offscreen mode.

```sh
QT_QPA_PLATFORM=offscreen QT_API=pyside6 python -m pytest -q -rs
```

Tests use synthetic or attributed public examples. Some integrations require MAFFT, BLAST+ or an optional [reference panel](docs/fish_design/references/human_high_abundance_sources.lock.json). The test summary lists skipped checks and reasons. See the [CI workflow](.github/workflows/ci.yml) for platform coverage.

To build a local application, use an empty output directory. The default is `.local/build/dist`.

```sh
python scripts/build.py
python scripts/validate_macos_bundle.py --manual .local/build/dist/SproutGene.app --report .local/bundle_validation.json
```

The [macOS guide](docs/macos-preview.md) covers local DMG creation and checks. Local signing does not establish Apple notarization. Before distributing binaries, review the [component notices](sproutgene/ui/license_assets/CM4/OVERVIEW.md) and provide the required corresponding sources and build materials.

## Author and contact

**Jie Zha** · [@zhajiecn](https://github.com/zhajiecn) · [zhajie1@smart.org.cn](mailto:zhajie1@smart.org.cn)

## Citation and license

If SproutGene supports your research, please cite the version you used. See [CITATION.cff](CITATION.cff) for machine-readable metadata.

> Zha, J. *SproutGene* (version 0.3.4) [Computer software].

Copyright © 2026 Jie Zha. SproutGene’s own code and documentation are licensed under the [GNU General Public License, version 3 only](LICENSE) (`GPL-3.0-only`), without warranty. Third-party works retain their own terms. The [standalone Primer3 engine](third_party/primer3_engine/NOTICE.md) is distributed under GPL-3.0-or-later. See the [license scope](sproutgene/ui/license_assets/Application/LICENSE_SCOPE.json) and [usage notes](USER_AGREEMENT.md).
