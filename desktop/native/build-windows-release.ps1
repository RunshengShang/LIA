param(
    [Parameter(Mandatory)][string] $Source,
    [Parameter(Mandatory)][string] $Electron,
    [Parameter(Mandatory)][string] $Output,
    [Parameter(Mandatory)][string] $Python,
    [string] $Inno = 'C:\Program Files (x86)\Inno Setup 6\ISCC.exe'
)

$ErrorActionPreference = 'Stop'
$Source = [IO.Path]::GetFullPath($Source)
$Output = [IO.Path]::GetFullPath($Output)
$Python = [IO.Path]::GetFullPath($Python)
$Electron = [IO.Path]::GetFullPath($Electron)
$desktop = Join-Path $Source 'desktop'
$kernel = Join-Path $Source 'LIA1.0.0'
if (!(Test-Path -LiteralPath $kernel)) { $kernel = Join-Path $Source 'kernel' }
$native = Join-Path $kernel 'runtime/win32-x64'
$manifest = Get-Content -Raw (Join-Path $native 'sha256.json') | ConvertFrom-Json
foreach ($prop in $manifest.PSObject.Properties) {
    $name = $prop.Name
    $hash = (Get-FileHash -LiteralPath (Join-Path $native $name) -Algorithm SHA256).Hash
    if ($hash -ine $prop.Value) { throw "Windows worker does not match manifest: $name" }
}
if ((& (Join-Path $native 'lia-downstream.exe') --version) -ne 'LIA1.0.0') { throw 'Incorrect downstream version' }
$version = (Get-Content -Raw (Join-Path $desktop 'package.json') | ConvertFrom-Json)
if ($version.version -ne '1.0.0' -or (Get-Content (Join-Path $Electron 'version')).Trim() -ne $version.devDependencies.electron) {
    throw 'Incorrect desktop or Electron version'
}

$product = Join-Path $Output 'LIA-Windows-x64'
if (Test-Path -LiteralPath $product) { throw "Already staged: $product" }
$resources = Join-Path $product 'resources'
$app = Join-Path $resources 'app'
$appKernel = Join-Path $resources 'LIA1.0.0'
$runtime = Join-Path $appKernel 'runtime'
$pythonTarget = Join-Path $appKernel 'python'
New-Item -ItemType Directory -Force $product | Out-Null
Get-ChildItem -LiteralPath $Electron -Force | Copy-Item -Destination $product -Recurse
New-Item -ItemType Directory -Force $app,$runtime,$pythonTarget | Out-Null
Rename-Item -LiteralPath (Join-Path $product 'electron.exe') -NewName 'LIA.exe'
& (Join-Path $desktop 'native/set-icon.ps1') -Executable (Join-Path $product 'LIA.exe') -Icon (Join-Path $desktop 'ui/assets/lia.ico')

Get-ChildItem -LiteralPath $desktop -Filter '*.cjs' | Where-Object Name -NotLike '*.test.cjs' | Copy-Item -Destination $app
foreach ($name in 'main.cjs','preload.cjs','task-preferences.cjs','job-timing.cjs','linux-engine.cjs') {
    if (!(Test-Path -LiteralPath (Join-Path $app $name))) { throw "Missing desktop module $name" }
}
foreach ($name in 'package.json','ui','lia-format-export.py','remote-runner.py','saved-ssh.py') {
    Copy-Item -LiteralPath (Join-Path $desktop $name) -Destination $app -Recurse
}
if (Test-Path -LiteralPath (Join-Path $desktop 'assistant/evidence')) {
    $evTarget = New-Item -ItemType Directory -Force (Join-Path $app 'assistant/evidence')
    foreach ($evName in 'workflows.json','qa-scenarios.json','qa-beginner.json') {
        Copy-Item -LiteralPath (Join-Path $desktop ('assistant/evidence/' + $evName)) -Destination $evTarget.FullName
    }
}
Copy-Item -LiteralPath (Join-Path $kernel 'lia'),(Join-Path $kernel 'lib') -Destination $appKernel -Recurse
Copy-Item -LiteralPath $native,(Join-Path $kernel 'runtime/auto-model') -Destination $runtime -Recurse
$license = Join-Path $kernel 'core/LICENSE'
if (!(Test-Path -LiteralPath $license -PathType Leaf)) { $license = Join-Path $Source 'LICENSE' }
Copy-Item -LiteralPath $license,(Join-Path $kernel 'core/licenses') -Destination $appKernel -Recurse

# Build a relocatable Python runtime from a matching x64 CPython installation.
$py = Get-ChildItem -LiteralPath $Python -File | Where-Object { $_.Name -match '^(python(\d+)?\.dll|python\.exe|vcruntime\d+(_\d+)?\.dll|LICENSE\.txt)$' }
$py | Copy-Item -Destination $pythonTarget
$minor = & (Join-Path $Python 'python.exe') -c 'import sys; print(str(sys.version_info.major)+str(sys.version_info.minor))'
$zip = Join-Path $pythonTarget "python$minor.zip"
$pathConfig = Join-Path $pythonTarget "python$minor._pth"
& (Join-Path $Python 'python.exe') -I (Join-Path $desktop 'native/bundle-stdlib.py') (Join-Path $Python 'Lib') $zip
if ($LASTEXITCODE) { throw 'Could not bundle Python standard library' }
New-Item -ItemType Directory (Join-Path $pythonTarget 'DLLs') | Out-Null
Get-ChildItem -LiteralPath (Join-Path $Python 'DLLs') -File | Where-Object { $_.Name -notmatch 'tkinter|tcl|^tk86' } | Copy-Item -Destination (Join-Path $pythonTarget 'DLLs')
Set-Content -LiteralPath $pathConfig -Encoding ascii -Value @("python$minor.zip",'.','DLLs')
$actual = & (Join-Path $pythonTarget 'python.exe') -I (Join-Path $appKernel 'lia') --version
if ($LASTEXITCODE -or $actual -ne 'LIA1.0.0') { throw 'Bundled kernel entry point could not start' }

$iss = Join-Path $Output 'windows-installer.iss'
$icon = Join-Path $desktop 'ui/assets/lia.ico'
$setup = [IO.File]::ReadAllText((Join-Path $desktop 'native/windows-installer.iss')) `
    -replace '(?m)^SetupIconFile=.*$', ('SetupIconFile=' + $icon.Replace('$','$$')) `
    -replace '(?m)^AppVersion=.*$', 'AppVersion=1.0.0' `
    -replace '(?m)^AppPublisher=.*$', 'AppPublisher=LIA' `
    -replace '(?m)^VersionInfoVersion=.*$', 'VersionInfoVersion=1.0.0.0' `
    -replace '(?m)^OutputBaseFilename=.*$', 'OutputBaseFilename=LIA-1.0.0-Desktop-Windows-x64-Setup'
[IO.File]::WriteAllText($iss,$setup)
& $Inno "/DPayloadDir=$product" "/DReleaseDir=$Output" $iss
if ($LASTEXITCODE) { throw 'Inno Setup failed' }
