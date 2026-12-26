# Only execute in a throwaway Windows runner. Use an isolated destination and HKCU.
$ErrorActionPreference = 'Stop'
$PSNativeCommandUseErrorActionPreference = $true
if ($env:RUNNER_OS -ne 'Windows' -or $env:GITHUB_ACTIONS -ne 'true' -or
    $env:CI_MACHINE -ne 'github-hosted' -or
    (Get-Location).Path -ne (Resolve-Path "$PSScriptRoot/../..").Path) { throw 'Disposable Windows CI only' }
$stage = (Resolve-Path '.local/windows/runs/i').Path
$setup = "$stage\output\SproutGene-0.3.2.1-Windows-x64-Setup.exe"
$fixture = "$stage\output\UpgradeFixture.exe"
$custom = "$stage\中文 路径\SproutGene"
$default = Join-Path $env:LOCALAPPDATA 'Programs\SproutGene'
$target = $default
$exe = "$target\SproutGene.exe"
$record = 'HKCU:\Software\SproutGene\WindowsSetup'
$menu = Join-Path ([Environment]::GetFolderPath('Programs')) 'SproutGene.lnk'
$desktop = Join-Path ([Environment]::GetFolderPath('DesktopDirectory')) 'SproutGene.lnk'
$classes = 'HKCU:\Software\Classes'
$ext = "$classes\.sgene"
$progId = 'SproutGene.Project.1'
$prog = "$classes\$progId"
$uninstall = 'HKCU:\Software\Microsoft\Windows\CurrentVersion\Uninstall\SproutGene.Windows.x64_is1'
$common = @('/VERYSILENT','/SUPPRESSMSGBOXES','/NORESTART','/SP-')
$sample = "$stage\样本 测试.sgene"
$script:linkFailure = $false

function Confirm-Condition($Value, [string]$Message) {
    if (!$Value) { throw $Message }
    Write-Host "PASS $Message"
}
function Read-Default([string]$Key) {
    if (Test-Path -LiteralPath $Key) { return (Get-Item -LiteralPath $Key).GetValue('') }
}
function Invoke-Candidate([string]$File, [string]$Label, [string]$Tasks,
                          [string]$Directory = '', [switch]$Blocked) {
    $log = "$stage\$Label.log"
    $params = $common + @("/LOG=""$log""")
    if ($Directory) { $params += "/DIR=""$Directory""" }
    if ($Tasks) { $params += "/MERGETASKS=""$Tasks""" }
    $p = Start-Process -FilePath $File -ArgumentList $params -PassThru
    if (!$p.WaitForExit(150000)) { throw "Timed out at $Label" }
    if ($Blocked) {
        if ($p.ExitCode -eq 0) { Get-Content -LiteralPath $log -Tail 20 }
        Confirm-Condition ($p.ExitCode -ne 0) "$Label safely refused"
    } elseif ($p.ExitCode -ne 0) {
        Get-Content -LiteralPath $log -Tail 28
        throw "$Label failed with exit code $($p.ExitCode)"
    }
}
function Test-Link([string]$Path) {
    if (!(Test-Path -LiteralPath $Path)) {
        Write-Host "Missing shortcut at $Path"
        $script:linkFailure = $true
        return
    }
    $shell = New-Object -ComObject Shell.Application
    $item = $shell.NameSpace((Split-Path $Path -Parent)).ParseName((Split-Path $Path -Leaf))
    $actual = $item.GetLink.Path
    Write-Host "Shortcut: $Path -> $actual (expected $exe)"
    if ($actual -ne $exe) { $script:linkFailure = $true }
    else { Write-Host 'PASS Shortcut resolves to installed app' }
}
function Test-Version([string]$Version) {
    $stored = Get-ItemPropertyValue $record InstallDir
    $location = Get-ItemPropertyValue $uninstall InstallLocation
    Confirm-Condition ($stored.TrimEnd('\') -eq $target -and $location.TrimEnd('\') -eq $target) 'Registry paths match destination'
    Confirm-Condition ((Get-ItemPropertyValue $uninstall DisplayVersion) -eq $Version) "Registered $Version"
}
function Remove-Candidate([string]$Label) {
    $path = (Get-ItemPropertyValue $uninstall UninstallString).Trim('"')
    Confirm-Condition ((Split-Path $path -Parent) -eq $target) 'Uninstaller belongs to this test'
    Invoke-Candidate $path $Label ''
    for ($n=0; $n -lt 60 -and (Test-Path $path); $n++) { Start-Sleep -Milliseconds 500 }
    foreach ($item in @($exe,$menu,$desktop,$prog,$uninstall,$record,"$target\_internal\primer3_engine\bin\primer3_core.exe")) {
        if (Test-Path $item) { throw "Unexpected residue $item" }
    }
    Confirm-Condition ((Get-FileHash $sample).Hash -eq $sampleHash) "$Label preserves user project"
}
function Open-Project([string]$Path) {
    Start-Process -FilePath $Path -Verb Open
    for ($n = 0; $n -lt 120; $n++) {
        Start-Sleep -Milliseconds 500
        $window = Get-Process -Name SproutGene -ErrorAction SilentlyContinue |
            Where-Object { $_.Path -eq $exe -and $_.MainWindowTitle.Contains((Split-Path $Path -Leaf)) } |
            Select-Object -First 1
        if ($window) { return $window }
        if ($n % 4 -eq 3) {
            foreach ($app in (Get-Process -Name SproutGene -ErrorAction SilentlyContinue)) {
                if ($app.Path -eq $exe) {
                    python -X utf8 installer/windows/check_wizard.py restore $app.Id | Out-Host
                }
            }
        }
    }
    Get-Process -Name SproutGene -ErrorAction SilentlyContinue | Select-Object Id,MainWindowTitle | Out-Host
    throw 'Windows shell did not open the expected project window'
}

foreach ($item in @($ext,$prog,$menu,$desktop,$target,$custom,$uninstall,'HKCU:\Software\SproutGene\WindowsSetup')) {
    if (Test-Path $item) { throw "Refusing to alter an existing installation or association: $item" }
}
$others = @('.gb','.dna') | ForEach-Object { "$_=$(Read-Default "$classes\$_")" }
Copy-Item 'sproutgene/ui/help_assets/examples/dna.sgene' -Destination $sample
$sampleHash = (Get-FileHash $sample).Hash

# Check silent failures separately from the real wizard. Never pass /DIR for the default test.
$bad = "$stage\occupied"
New-Item -ItemType Directory $bad | Out-Null
Copy-Item $sample "$bad\keep.sgene"
Invoke-Candidate $setup 'fresh-occupied' '' -Directory $bad -Blocked
Confirm-Condition ((Get-FileHash "$bad\keep.sgene").Hash -eq $sampleHash) 'Preserved unrelated file'
Invoke-Candidate $setup 'too-long' '' -Directory ("$stage\" + ('a' * 85)) -Blocked
Invoke-Candidate $setup 'system' '' -Directory "$env:WINDIR\SproutGene" -Blocked
$junction = "$stage\link"
New-Item -ItemType Junction -Path $junction -Target $bad | Out-Null
Invoke-Candidate $setup 'linked-parent' '' -Directory "$junction\New" -Blocked
Confirm-Condition (!(Test-Path "$bad\New") -and !(Test-Path $record) -and !(Test-Path $uninstall)) 'Rejected paths leave no installation'

# Drive the actual wizard, without /DIR, and verify the real install destinations.
python -X utf8 installer/windows/check_wizard.py default
Test-Version '0.3.2.1'
Test-Link $menu
Remove-Candidate 'remove-default'

# Test 0.3.0.1 separately when the original test artifact is available.
if (Test-Path "$stage/previous.exe") {
    if ((Get-FileHash "$stage/previous.exe").Hash -ne '8163fbb3a6417cdd0ff01b53206d8d8a6e366e382f4f36c73c6226346db3bafa') {
        throw 'Unexpected legacy upgrade baseline'
    }
    Invoke-Candidate "$stage/previous.exe" 'legacy' '!desktopicon,!associate'
    Test-Version '0.3.0.1'
    Invoke-Candidate $setup 'legacy-upgrade' '!desktopicon,!associate'
    Test-Version '0.3.2.1'
    foreach ($obsolete in @('ucrtbase.dll','_tk_data','_tcl_data','tcl8','_tkinter.pyd')) {
        Confirm-Condition (!(Test-Path "$target\_internal\$obsolete")) "Legacy removal $obsolete"
    }
    Remove-Candidate 'remove-legacy'
}
$prior = '0.3.0.0'
if (Test-Path "$stage/released.exe") {
    $fixture = "$stage/released.exe"
    if ((Get-FileHash $fixture).Hash -ne 'e8a3e31763375e0c5d970d371a8525b06f28a82f7dbc0a3e8d84ff730aa455d3') {
        throw 'Unexpected 0.3.0.2 upgrade baseline'
    }
    $prior = '0.3.0.2'
}
# Test Preview 1 independently. Use the latest public installer for the full lifecycle.
if (Test-Path "$stage/preview2.exe") {
    if ((Get-FileHash "$stage/preview2.exe").Hash -ne '4d5a0cfe8f47ce6dd3109f8360ef40e6ce401f5fb8ba7ef4717f50a2f1f532f2') {
        throw 'Unexpected Preview 2 upgrade baseline'
    }
    Invoke-Candidate $fixture 'install-preview1' '!desktopicon,!associate'
    Test-Version $prior
    Invoke-Candidate $setup 'upgrade-preview1' '!desktopicon,!associate'
    Test-Version '0.3.2.1'
    Remove-Candidate 'remove-preview1'
    $fixture = "$stage/preview2.exe"
    $prior = '0.3.0.3'
}
Write-Host "Upgrade baseline $prior"
Invoke-Candidate $fixture 'previous' 'desktopicon,associate'
Test-Version $prior
Write-Host "Installed at $(Get-ItemPropertyValue $uninstall InstallLocation)"
Confirm-Condition (Test-Path -LiteralPath $exe) 'Installed application at requested destination'
Test-Link $menu
Test-Link $desktop
Confirm-Condition ((Read-Default $ext) -eq $progId) 'Opt-in .sgene association'
Confirm-Condition ((Read-Default "$prog\shell\open\command") -eq ('"' + $exe + '" "%1"')) 'Quoted project path'
Invoke-Candidate $setup 'attempt-move' '' -Directory $custom -Blocked
Test-Version $prior
Confirm-Condition (!(Test-Path $custom)) 'Cross-directory upgrade did not create a second install'
$originalDir = Get-ItemPropertyValue $record InstallDir
try {
    Set-ItemProperty -Path $record -Name InstallDir -Value "$stage\Offline"
    Invoke-Candidate $setup 'conflicting-record' '' -Blocked
} finally { Set-ItemProperty -Path $record -Name InstallDir -Value $originalDir }
Test-Version $prior
$project = Open-Project $sample
Write-Host 'PASS Windows shell opened Chinese and space-containing project name'
Invoke-Candidate $setup 'busy' 'desktopicon,associate' -Blocked
Test-Version $prior
$project.Refresh()
Confirm-Condition (!$project.HasExited) 'Updating a running installation leaves its window alive'
if (!$project.CloseMainWindow() -or !$project.WaitForExit(30000)) { throw 'Clean application exit failed' }
$lock = [IO.File]::Open("$target\_internal\primer3_engine\bin\ntthal.exe", 'Open', 'Read', 'Read')
try {
    Invoke-Candidate $setup 'engine-busy' 'desktopicon,associate' -Blocked
    Test-Version $prior
} finally { $lock.Dispose() }
$settings = 'HKCU:\Software\SproutGene\SproutGene'
if (!(Test-Path $settings)) { New-Item $settings -Force | Out-Null }
New-ItemProperty $settings -Name 'UpgradeTest' -Value '示例' | Out-Null
$inside = "$target\用户项目.sgene"
Copy-Item $sample $inside
Set-Content -LiteralPath "$target\README-Windows.txt" -Value 'Fixture of a file replaced by upgrade'
python -X utf8 installer/windows/check_wizard.py upgrade
Test-Version '0.3.2.1'
Test-Link $desktop
Test-Link $menu
Confirm-Condition ((Get-FileHash $inside).Hash -eq $sampleHash) 'Upgrade preserves project'
foreach ($obsolete in @('ucrtbase.dll', 'libssl-3-x64.dll', '_tkinter.pyd')) {
    Confirm-Condition (!(Test-Path "$target\_internal\$obsolete")) "Retired $obsolete"
}
python -m scripts.verify_windows_install $stage $target upgrade
Confirm-Condition ((Get-ItemPropertyValue $settings UpgradeTest) -eq '示例') 'Preserved test setting'
Remove-Candidate 'remove-upgrade'
Confirm-Condition ((Get-ItemPropertyValue $settings UpgradeTest) -eq '示例') 'Preserved test setting'
Confirm-Condition (!(Read-Default $ext)) 'Removed own association'
Confirm-Condition ((Get-FileHash $inside).Hash -eq $sampleHash) 'Uninstall preserves unmanaged project inside application directory'
Invoke-Candidate $setup 'occupied' 'desktopicon,associate' -Directory $target -Blocked
Confirm-Condition ((Get-FileHash $inside).Hash -eq $sampleHash) 'Unmanaged destination preserved'
Move-Item -LiteralPath $inside -Destination "$stage\preserved.sgene"

# Reinstall at a different path and repeat without /DIR to check remembered location.
$target = $custom
$exe = "$target\SproutGene.exe"
Write-Host "Reinstall drives $([IO.Path]::GetPathRoot($default)) -> $([IO.Path]::GetPathRoot($target))"
python -X utf8 installer/windows/check_wizard.py custom
Test-Version '0.3.2.1'
Test-Link $menu
Invoke-Candidate $setup 'custom' 'desktopicon,associate'
Test-Version '0.3.2.1'
Test-Link $menu
Test-Link $desktop
Confirm-Condition ((Read-Default "$prog\shell\open\command") -eq ('"' + $exe + '" "%1"')) 'Shell uses new location'
$project = Open-Project $sample
if (!$project.CloseMainWindow() -or !$project.WaitForExit(30000)) { throw 'Custom app did not close' }
Invoke-Candidate $setup 'remembered' 'desktopicon,associate'
Test-Version '0.3.2.1'
Confirm-Condition (!(Test-Path "$default\SproutGene.exe")) 'Repair did not reinstall in the default location'
Remove-Candidate 'remove-custom'

# A Preview 2 installation on a different drive must retain its path without /DIR.
if (Test-Path "$stage/preview2.exe") {
    Invoke-Candidate "$stage/preview2.exe" 'prior-custom' '!desktopicon,!associate' -Directory $custom
    Test-Version '0.3.0.3'
    Invoke-Candidate $setup 'upgrade-custom' '!desktopicon,!associate'
    Test-Version '0.3.2.1'
    Test-Link $menu
    Remove-Candidate 'remove-custom-upgrade'
    Invoke-Candidate "$stage/preview2.exe" 'rollback-custom' '!desktopicon,!associate' -Directory $custom
    Test-Version '0.3.0.3'
    Remove-Candidate 'remove-rollback'
}

# Existing handler, opt out, opt in without takeover and uninstall.
New-Item -Path $ext -Force | Out-Null
Set-Item -Path $ext -Value 'Test.PreviousHandler'
New-Item -ItemType Directory -Force $target | Out-Null
Confirm-Condition (@(Get-ChildItem -LiteralPath $target -Force).Count -eq 0) 'Existing empty target'
Invoke-Candidate $setup 'clean' '!desktopicon,!associate' -Directory $target
Test-Version '0.3.2.1'
Test-Link $menu
Confirm-Condition (!(Test-Path $desktop) -and !(Test-Path $prog)) 'Fresh installation honors opt-out'
python -m scripts.verify_windows_install $stage $target clean
Invoke-Candidate $setup 'repair' 'desktopicon,associate'
Test-Link $desktop
Confirm-Condition ((Read-Default $ext) -eq 'Test.PreviousHandler' -and (Test-Path $prog)) 'Previous handler preserved on opt-in'
Invoke-Candidate $setup 'deselect' '!desktopicon,!associate'
Confirm-Condition (!(Test-Path $desktop) -and !(Test-Path $prog)) 'Deselect previously enabled integration'
Remove-Candidate 'remove-clean'
Confirm-Condition ((Read-Default $ext) -eq 'Test.PreviousHandler') 'Uninstall preserves other handler'
$after = @('.gb','.dna') | ForEach-Object { "$_=$(Read-Default "$classes\$_")" }
Confirm-Condition (!(Compare-Object $others $after)) 'Unrelated .gb and .dna defaults unchanged'
Confirm-Condition (!$script:linkFailure) 'All links verified'
Write-Host 'PASS Windows installer lifecycle'
