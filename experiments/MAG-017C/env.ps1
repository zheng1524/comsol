$ErrorActionPreference='Stop'
Set-Location -LiteralPath $PSScriptRoot
$env:PYTHONUTF8='1'
$env:PYTHONPATH="$PSScriptRoot\local\deps;D:\workplace\crawl005-deps"
$env:OPENBLAS_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
$env:MKL_NUM_THREADS='1'
$py='D:\workplace\crawl002-env\Scripts\python.exe'
$dir=Join-Path $PSScriptRoot 'local'
if(-not (Test-Path -LiteralPath $dir)){New-Item -Path $dir -ItemType Directory|Out-Null}
