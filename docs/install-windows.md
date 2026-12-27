# SproutGene 0.3.3 · Windows 11 x64 preview candidate

Use a standard account. The interface and offline help are in Chinese. Python and Qt are included. This build is unsigned. Obtain it from a trusted source. In PowerShell, compare the output below with SHA256SUMS.txt. Stop if the digest differs or Windows blocks execution. Keep protection enabled.

```powershell
Get-FileHash .\SproutGene-0.3.3*-Windows-x64* -Algorithm SHA256
```

## Choose or change the installation folder

* **New installation** — Select Browse and choose a parent folder. Verify the final path, for example `D:\Research Apps\SproutGene`. Alternatively type the full destination. The default is `%LOCALAPPDATA%\Programs\SproutGene`. Confirm the location on the Ready page. Use Back to edit it.
* **Location** — Choose an empty or new writable folder on a local fixed drive. Avoid drive roots, system folders, network shares and linked folders. If the path is too long, try a shorter location such as `D:\Apps\SproutGene`.
* **Upgrade or repair** — Save all work and exit first. Setup 0.3.3.2 can update 0.3.0.2 / 0.3.0.3 / 0.3.2.1 / 0.3.3.1 in place. When a previous installation is found, Setup skips folder selection and shows the existing location for confirmation.
* **Move to another drive** — Verify a backup of your projects outside the application folder. Uninstall via Settings > Apps > Installed apps. Run the new installer and choose a new folder. Projects, preferences and recovery data are not moved by changing the program folder. Restore an offline drive before trying again.
* **Launch and rollback** — Desktop and .sgene integration are optional. Start from the Start menu. Use Open with if another application is the default. To roll back, uninstall the test build and use the verified previous installer and backups.
* **ZIP** — Extract the whole archive into a separate folder. Keep `_internal` next to SproutGene.exe. Both editions can share settings and recovery data in the same account.

Edit, save and reopen a built-in example first. MAFFT, BLAST+ and external databases are optional separate installations. Windows ARM and Windows 10 are outside this test scope.

[Report issues](https://github.com/zhajiecn/SproutGene/issues) with your README-Windows.txt build ID, OS version, display scaling and a public example. Remove private paths and research data. [Private security reports](../SECURITY.md) · [Build instructions](windows-build.md) · [Notices](../sproutgene/ui/license_assets/WINDOWS.md)

## Windows updates

Install 0.3.3.2 manually once. Help → Check for updates reads the Windows preview feed.
Daily checks are opt-in. Setup users can download on demand or choose automatic
download with a prompt or installation after normal exit. Portable users unpack
the verified ZIP into a new folder. Signed update metadata is separate from
Windows executable signing. Unpublished test artifacts are never offered.
