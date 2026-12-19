# SproutGene 0.3.0 · Windows 11 x64 preview candidate

Use a standard account. The interface and offline help are in Chinese. Python and Qt are included. This build is unsigned. Obtain it from a trusted source. In PowerShell, compare the output below with SHA256SUMS.txt. Stop if the digest differs or Windows blocks execution. Keep protection enabled.

```powershell
Get-FileHash .\SproutGene-0.3.0-Windows-x64* -Algorithm SHA256
```

* **Setup** installs for the current user under %LOCALAPPDATA%\Programs\SproutGene. Select optional desktop and .sgene integration. Launch from Start. Use Open with if another application is the default.
* **ZIP** needs full extraction into a fresh short path. Keep _internal next to SproutGene.exe. The two editions can share settings and recovery data in the same account.
* **Upgrade or roll back** after saving project copies outside the program folder and closing all windows. Install 0.3.0.2 over 0.3.0.1. To revert, uninstall via Settings > Apps > Installed apps, then use your verified earlier test package and backup. User settings can remain after uninstall. Keep each extracted ZIP in a separate directory.

Edit, save and reopen a built-in example first. MAFFT, BLAST+ and external databases are optional separate installations. Windows ARM and Windows 10 are outside this test scope.

[Report issues](https://github.com/zhajiecn/SproutGene/issues) with your README-Windows.txt build ID, OS version, display scaling and a public example. Remove private paths and research data. [Private security reports](../SECURITY.md) · [Build instructions](windows-build.md) · [Notices](../sproutgene/ui/license_assets/WINDOWS.md)
