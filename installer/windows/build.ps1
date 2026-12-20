# Run after validating the portable candidate in this checkout.
param([string]$Revision = $env:GITHUB_SHA)
$ErrorActionPreference = 'Stop'
$PSNativeCommandUseErrorActionPreference = $true
$root = (Get-Location).Path
if ((Resolve-Path "$PSScriptRoot/../..").Path -ne $root -or
    (Split-Path $root -Leaf) -ne 'SproutGene_windows') { throw 'Wrong checkout' }
$work = Join-Path $root '.local/windows/runs'
$stage = Join-Path $work 'i'
$tools = Join-Path $work 'inno'
if ((Test-Path $stage) -or (Test-Path $tools)) { throw 'Use a fresh build directory' }
python -m scripts.prepare_windows_installer "$work/candidate" $stage $Revision

function Get-VerifiedFile([string]$Url, [string]$FileName, [string]$Expected) {
    Invoke-WebRequest -Uri $Url -OutFile $FileName -MaximumRetryCount 2
    if ((Get-FileHash -Algorithm SHA256 -LiteralPath $FileName).Hash -ne $Expected) {
        throw "Checksum mismatch for $FileName"
    }
}
$limits = Get-Content -Raw -LiteralPath "$stage/limits.json" | ConvertFrom-Json
$bounds = @("/DLongestEntry=$($limits.longest)", "/DPayloadBytes=$($limits.bytes)")
$compiler = Join-Path $work 'innosetup-6.7.4.exe'
Get-VerifiedFile 'https://github.com/jrsoftware/issrc/releases/download/is-6_7_4/innosetup-6.7.4.exe' $compiler 'a549929319f9120716677c685535ca4671e4b937b5fdc87e2585f32d8eb30e8c'
Get-VerifiedFile 'https://raw.githubusercontent.com/jrsoftware/issrc/is-6_7_4/Files/Languages/Unofficial/ChineseSimplified.isl' "$stage/ChineseSimplified.isl" '7d544b9bb1d142cfa11f2e5d3cc8abe2e55f8e066c5124e3772675aa236e1278'
$process = Start-Process -FilePath $compiler -ArgumentList @('/portable=1','/currentuser','/verysilent','/suppressmsgboxes','/norestart','/noicons',"/dir=""$tools""") -Wait -PassThru
if ($process.ExitCode -ne 0) { throw "Compiler setup failed $($process.ExitCode)" }
$iscc = Join-Path $tools 'ISCC.exe'
$spec = Join-Path $PSScriptRoot 'SproutGene.iss'
& $iscc /Qp @bounds "/DStage=$stage" /DUpgradeFixture $spec
& $iscc /Qp @bounds "/DStage=$stage" $spec
Get-ChildItem -Path "$stage/output/*.exe" | Get-FileHash -Algorithm SHA256 | Format-List
