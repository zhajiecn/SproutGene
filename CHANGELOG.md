# Changelog

This log starts with the 0.2.6 source snapshot. Version numbers identify
the application code. See the release page for publication time and tested systems.

## Windows x64 0.3.3.1 · test build

- Fit feature names along circular tracks and keep them readable during rotation and selection.
- Render the same curved labels in PNG, SVG and PDF exports. PDF readers may split curved names.
- Keep the 1.4 project format and check in-place upgrades from Windows 0.3.2.1.

## Windows x64 0.3.2.1 · Preview 1

- Keep feature colors in sync across the sequence, map, feature table and exports.
- Preview flanking primer pairs, compare an optional control and export results.
- Keep the main window usable while working with tools. Check document ownership before writing.
- Preserve the 1.4 project format and test installation over both Windows previews.

## Windows x64 installer 0.3.0.3 · Preview 2

- Show Browse and a destination field on first installation. Display the selected location before installation.
- Keep upgrades and repairs in the original directory. Back up projects and uninstall before moving to another drive.
- Validate the destination in interactive and unattended setups. Test the bilingual wizard and the upgrade from the published installer.

## Windows x64 Preview 1 · 2026-12-20

- Application 0.3.0, Windows file and installer version 0.3.0.2. Preserves the 1.4 project format.
- Added frozen timezone and numerical checks, Windows notices and bilingual setup guides.
- Build the per-user installer from the validated ZIP. Test project exchange, shell integration, upgrade and removal.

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
