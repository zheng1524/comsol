param([string]$Python='D:\workplace\crawl002-env\Scripts\python.exe')
$ErrorActionPreference='Stop'
$target=Join-Path $PSScriptRoot ('local\replay-'+(Get-Date -Format 'yyyyMMdd-HHmmss'))
New-Item -ItemType Directory -Path $target | Out-Null
Copy-Item -Path (Join-Path $PSScriptRoot '*.py') -Destination $target
Copy-Item -LiteralPath (Join-Path $PSScriptRoot 'config.json') -Destination $target
$env:MAG013_OLD=(Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '..\MAG-012\study')).Path
$env:PYTHONUTF8='1'
if (Test-Path -LiteralPath 'D:\workplace\crawl005-deps') { $env:PYTHONPATH='D:\workplace\crawl005-deps' }
Push-Location -LiteralPath $target
try {
    & $Python -u worker.py repeat
    if($LASTEXITCODE) {throw "Inspect replay checkpoints in $target"}
} finally { Pop-Location }
