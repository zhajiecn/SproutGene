# Exercise only on a disposable runner. The production package is never altered.
$ErrorActionPreference = 'Stop'
$PSNativeCommandUseErrorActionPreference = $true
if ($env:RUNNER_OS -ne 'Windows' -or $env:GITHUB_ACTIONS -ne 'true' -or
    $env:CI_MACHINE -ne 'github-hosted' -or
    (Get-Location).Path -ne (Resolve-Path "$PSScriptRoot/../..").Path) { throw 'Disposable Windows CI only' }
$stage = (Resolve-Path '.local/windows/runs/i').Path
$lab = (Resolve-Path '.local/windows/runs/lab').Path
$target = "$stage\升级 演练\SproutGene"
$exe = "$target\SproutGene.exe"
$common = @('/VERYSILENT','/SUPPRESSMSGBOXES','/NORESTART','/SP-')
$old = "$stage\prior033.exe"
$setup = "$stage\output\SproutGene-0.3.3.2-Windows-x64-Setup.exe"
function Invoke-TestSetup([string]$file, [string[]]$flags) {
    $proc = Start-Process $file -ArgumentList $flags -PassThru
    if (!$proc.WaitForExit(120000) -or $proc.ExitCode -ne 0) { throw "Setup failure $file" }
}
function Assert-AppVersion([string]$build) {
    $info = (Get-Item -LiteralPath $exe).VersionInfo
    $actual = @($info.FileMajorPart,$info.FileMinorPart,$info.FileBuildPart,$info.FilePrivatePart) -join '.'
    if ($actual -ne $build) { throw "Wrong app version $actual" }
}
if (Test-Path $target) { throw 'Expected empty rehearsal location' }
foreach ($mode in @('manual','exit','restart')) {
    Invoke-TestSetup $old ($common + @("/DIR=""$target"""))
    Assert-AppVersion '0.3.3.1'
    if ($mode -eq 'manual') {
        Invoke-TestSetup $setup $common
    } else {
        $client = "$lab\client\.local\windows\runs\probe\dist\SproutGene"
        Copy-Item -Path "$client\*" -Destination $target -Recurse -Force
        $env:SG_REHEARSAL = $lab
        $env:SG_ACTION = $mode
        $proc = Start-Process $exe -PassThru
        if (!$proc.WaitForExit(85000) -or $proc.ExitCode -ne 0) {
            Get-Content "$lab\$mode.log" -Tail 10 -ErrorAction SilentlyContinue
            Get-Content "$lab\helper-error.log" -Tail 20 -ErrorAction SilentlyContinue
            throw "Rehearsal client failed $mode"
        }
        Get-Content "$lab\$mode.log" -Tail 10
        $state = ''
        for ($i=0; $i -lt 120; $i++) {
            if (Test-Path "$lab\$mode\result.json") {
                $state = (Get-Content "$lab\$mode\result.json" -Raw | ConvertFrom-Json).state
                if ($state -in @('success','failed')) { break }
            }
            Start-Sleep 1
        }
        if ($state -ne 'success') {
            Get-Content "$lab\helper-error.log" -Tail 20 -ErrorAction SilentlyContinue
            throw "Supervisor $mode failed ($state)"
        }
        Start-Sleep 6
        $apps = @(Get-Process SproutGene -ErrorAction SilentlyContinue | Where-Object { $_.Path -eq $exe })
        if ($mode -eq 'exit' -and $apps.Count -ne 0) { throw 'Unexpected relaunch' }
        if ($mode -eq 'restart' -and $apps.Count -ne 1) { throw 'Missing relaunch' }
        foreach ($app in $apps) {
            $null = $app.CloseMainWindow()
            if (!$app.WaitForExit(6000)) { $app.Kill(); $app.WaitForExit() }
        }
    }
    Assert-AppVersion '0.3.3.2'
    Write-Host "PASS Windows $mode upgrade to 0.3.3.2"
    Invoke-TestSetup "$target\unins000.exe" $common
}
