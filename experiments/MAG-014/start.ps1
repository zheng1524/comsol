$ErrorActionPreference='Stop'
Set-Location -LiteralPath $PSScriptRoot
$env:PYTHONUTF8='1'
$env:PYTHONPATH='D:\workplace\crawl005-deps'
$env:OPENBLAS_NUM_THREADS='1'
$env:MKL_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
$py='D:\workplace\crawl002-env\Scripts\python.exe'
$localPath=Join-Path $PSScriptRoot 'local'
if (-not (Test-Path -LiteralPath $localPath)) {throw 'Start only in the audited worktree'}
$state=Get-Content -Raw -Encoding UTF8 -LiteralPath (Join-Path $localPath 'process.json') | ConvertFrom-Json
if (-not $state.exit -and (Get-Process -Id $state.pid -ErrorAction SilentlyContinue)) {throw 'Worker already active'}
$nativePath=Join-Path $localPath 'native.json'
if (Test-Path -LiteralPath $nativePath) {
    $n=Get-Content -Raw -Encoding UTF8 -LiteralPath $nativePath | ConvertFrom-Json
    if (-not $n.exit -and (Get-Process -Id $n.pid -ErrorAction SilentlyContinue)) {throw 'Native worker still active'}
}
$stamp=Get-Date -Format 'yyyyMMdd-HHmmss'
$stdout=Join-Path $localPath "queue-$stamp.log"
$stderr=Join-Path $localPath "queue-$stamp.err"
$job=Start-Process -FilePath $py -ArgumentList '-u worker.py resume publish' -WorkingDirectory $PSScriptRoot -WindowStyle Hidden -PassThru -RedirectStandardOutput $stdout -RedirectStandardError $stderr
Write-Output "launcher $($job.Id) stdout $stdout stderr $stderr"
