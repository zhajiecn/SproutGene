# Install the SproutGene 0.3.3 public preview

[简体中文](install-macos-zh-CN.md) · [Project home](../README.md)

**Requirements** · Apple Silicon Mac, macOS 15.0 deployment target. Check the chip and system version under Apple menu → About This Mac. The interface and offline help are in Chinese. Python is included. Back up projects before trying the preview and work on copies.

**Before opening** · The app uses an ad-hoc signature. It has no Apple Developer ID signature or Apple notarization. macOS may block first launch. Managed devices may restrict this installation. We tested the app on Apple Silicon with macOS 26.5.1 on a Mac where Gatekeeper was already disabled. Browser download and first launch under default security settings remain unverified. Keep your security protections enabled.

## 1. Choose and verify the download

Find v0.3.3 under [Releases](https://github.com/zhajiecn/SproutGene/releases/tag/v0.3.3). Confirm the repository is `zhajiecn/SproutGene`. Expand **Assets** and select **SproutGene-0.3.3-macOS-arm64.dmg**. The source and third-party archives are provided for developers and license review.

If you saved the DMG in Downloads, open Terminal and run these commands.

```sh
cd ~/Downloads
shasum -a 256 SproutGene-0.3.3-macOS-arm64.dmg
```

Compare all 64 characters with the DMG entry in SHA256SUMS.txt from the same release.

This check only confirms a byte match. If the digest differs, stop. Check the source and filename before downloading again from the official page.

## 2. Install and open

![SproutGene and the Applications shortcut in the previous 0.2.6 disk image](images/install-0.2.6.jpg)

1. Double-click the DMG. Drag **SproutGene** on the left to **Applications** on the right, or copy and paste the app into Applications. Wait for copying to finish.
2. Eject the disk image in Finder. Open SproutGene from Applications.
3. If the warning concerns only developer verification or notarization, check the origin and digest. If you trust the app and accept the risk, look under **System Settings → Privacy & Security** after attempting to launch it. Use **Open Anyway** only if macOS offers it for SproutGene. See [Apple Support](https://support.apple.com/en-us/102445).
4. Stop if macOS reports malware, damage or tampering. If there is no option to proceed, contact IT or report the problem. Leave Gatekeeper and download quarantine enabled.

## 3. Try, update or remove

Choose **帮助 → 示例项目…** (Help → Sample projects), then **建立示例副本…** to save a local copy. Switch between map and sequence views. Save a new project, close it and reopen it. Quit the app and relaunch it from Applications.

![Reference image of the map view with a synthetic example](images/map.png)

Before replacing an earlier preview, back up projects and quit the app. Keep a recoverable copy of your previous version. Test the update with a project copy. To uninstall, quit the app and move only SproutGene.app from Applications to the Trash. Manage projects, preferences and backups separately.

[Report an issue](https://github.com/zhajiecn/SproutGene/issues) with your macOS version, chip, warning text and redacted screenshots. For security or privacy concerns, follow the [private reporting guide](../SECURITY.md).

## Updates and offline installation

The 0.3.1 and 0.3.2 Mac releases can check for updates directly. Install 0.3.3 manually if upgrading from 0.3.0. Then open Help → 检查更新… to check now, or Help → 软件更新设置… to disable daily checks. A check contacts GitHub. Save your projects and export temporary results before confirming download and relaunch. Wait for active tasks, then review the restored windows.

For offline use, transfer the DMG and SHA256SUMS.txt from the official release using a trusted device. Verify the exact versioned filename and checksum before opening it. Back up the previous app and projects, quit, then replace only the app. If verification fails, stop. If startup fails, restore a verified older app and test with project copies. See the [maintainer guide](macos-updates.md).
