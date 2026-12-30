# Changelog

This log starts with the 0.2.6 source snapshot. Version numbers identify
the application code. See the release page for publication time and tested systems.

## 0.3.4 — macOS preview · 2026-12-30

- Open RNA and protein examples from the welcome page, File menu or document bar. Browse the sequence, overview, annotations and linear map together.
- Follow a coding feature to a read-only protein tab and navigate between linked selections during the session.
- Create an independent linear RNA or protein project, edit annotations, undo edits, color residues and export sequence files or full maps.
- New RNA and protein .sgene projects require this Mac release. Older Mac and current Windows releases cannot open them. Existing DNA projects keep their format.

## 0.3.3 — macOS preview · 2026-12-27

- Feature names now follow the curve of circular plasmid maps. Selecting a feature keeps its name visible.
- As the map rotates, each name changes reading direction as a unit. Names that do not fit follow the existing external label settings.
- PNG, SVG and PDF exports use the same curved layout. PDF readers may split a name when searching or copying text.

## 0.3.2 — macOS preview · 2026-12-24

- Edit or restore each feature's color from the map, sequence track or feature table.
- Design PCR primers outside a selected insert, preview binding sites and compare an optional control.
- Keep the main window available during design, analysis and reference tasks. Check the source document again before writing results.

## 0.3.1 — macOS update preview · 2026-12-23

- Optional daily checks and manual update controls in Help for configured Mac builds.
- Save affected projects across windows, wait for active tasks, then confirm installation and relaunch.
- Verify full disk images and signed, app-specific feeds with Sparkle 2.11.1.
- Install the first updater-enabled build manually. Source builds remain usable offline.

## 0.3.0 — Workspace and stability preview · 2026-12-19

- Open recent files on the welcome screen. Use focus mode, improved theme
  contrast and remembered panel settings to make more room for reading.
- Read sequence line endings and map labels more easily as the window changes size.
  Search and sort the feature table and jump to the same feature across views.
- Resize primer result columns, copy cells or rows, and export selected or
  all rows as CSV. Outdated results cannot be exported.
- Fix background pipe cleanup during cancellation and timeout, window shutdown
  races, file handles left open and deprecated mouse event calls.
- The Apple Silicon preview targets macOS 15.0. It is ad-hoc signed and
  lacks Apple notarization. First launch may be blocked.

## [0.2.6 — Public preview for macOS](https://github.com/zhajiecn/SproutGene/releases/tag/v0.2.6) · 2026-12-18

- Linked the English and Chinese project pages to GitHub Issues, CI and
  the release list. Added the canonical repository URL to CITATION.cff.
- Added the Apple Silicon DMG, application source, third-party materials and
  SHA-256 checksums. This ad-hoc build has no Apple Developer ID signature
  or notarization. See the [installation guide](docs/install-macos.md).
- The About dialog shows a fixed date of 2026-10-08. The released DMG was
  built on 2026-12-18.
- Adopted GPL-3.0-only for SproutGene's own code and documentation. Updated
  the license viewer, About dialog and Python package metadata. Third-party
  notices and separately licensed components keep their existing terms.
- Added English and Chinese project pages, citation metadata, contribution
  guidelines, a security policy and bilingual GitHub issue forms.
- Added checks for citation metadata and consistency between the repository
  and the license files displayed by the application.

## 0.2.6 — Source snapshot

- The desktop app links the plasmid map and sequence views, saves projects
  as `.sgene` files and includes offline help and synthetic examples.
- The Python package exposes the same record model to scripts.
- The source tree includes a synthetic GenBank example and local build
  scripts for the Apple Silicon application and drag-to-install disk image.
- The macOS preview was tested locally. Earlier local builds contain their
  original license text and are not release assets for this source snapshot.
