# Windows x64 build from source

Use a fresh, short directory named SproutGene_windows on Windows x64 with Python 3.11.9 x64, Git, PowerShell 7.4+ and MinGW-w64 x86_64 (GCC/G++ 15.2.0, mingw32-make) on PATH. Use a disposable test account. Start at the source root. For a source archive without .git set GITHUB_SHA to the 40-character source revision from the matching README-Windows.txt before running these commands.

```powershell
$ErrorActionPreference = 'Stop'
$PSNativeCommandUseErrorActionPreference = $true
if (Test-Path .git) { $env:GITHUB_SHA = git rev-parse HEAD }
if ($env:GITHUB_SHA -cnotmatch '^[0-9a-f]{40}$') { throw 'Source revision required' }
New-Item -ItemType Directory .local/windows/tmp | Out-Null
$env:TEMP = $env:TMP = "$PWD\.local\windows\tmp"
py -3.11 -m venv .local/windows/venv
$env:PATH = "$PWD\.local\windows\venv\Scripts;$env:PATH"
python -m pip install -r requirements.txt
python -m pip check
python scripts/build_primer3_engine_windows.py
python scripts/build_sanger_scores.py
$env:QT_API = 'pyside6'
$env:QT_QPA_PLATFORM = 'windows'
python -X utf8 -m pytest -q tests/test_g2_map_export.py
$env:QT_QPA_PLATFORM = 'offscreen'
python -X utf8 -m pytest -q --ignore=tests/test_g2_map_export.py
$run = '.local/windows/runs/candidate'
python scripts/build_windows.py $run
$info = "$run/dist/SproutGene/README-Windows.txt"
Copy-Item docs/windows-x64-test.txt $info
Add-Content $info "Build $env:GITHUB_SHA" -Encoding utf8
python scripts/validate_windows_bundle.py $run
./installer/windows/build.ps1 -Revision $env:GITHUB_SHA
```

The [CI workflow](../.github/workflows/windows.yml) also exercises native UI, file transfer and installer integration on disposable runners. Build scripts verify the bundled Primer3 archive and apply local patches. Inno Setup and the translation are downloaded by digest. Use candidate.zip and i/output/SproutGene-0.3.2.1-Windows-x64-Setup.exe under .local/windows/runs. UpgradeFixture.exe is for CI only. Build timestamps and platform toolchains may change binary hashes.

For modified Qt libraries, build matching shared x64 Qt modules and PySide6/Shiboken for the same Python ABI from the source archives in the accompanying materials. Replace the corresponding library files in a portable copy following the [replacement instructions](../sproutgene/ui/license_assets/WINDOWS.md), or install the replacement wheels into the virtual environment before freezing. Keep upstream license texts and corresponding sources with redistributions.
