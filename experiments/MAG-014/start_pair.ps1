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
foreach($label in 'recheck_3163_019','recheck_3163_019_A'){
    $p=Join-Path $localPath "$label/pid.json"
    if(Test-Path -LiteralPath $p) {
        $state=Get-Content -LiteralPath $p -Raw | ConvertFrom-Json
        if(-not $state.exit -and (Get-Process -Id $state.pid -ErrorAction SilentlyContinue)){throw "Native solver still running $label"}
    }
}
& $py -B pair_retry.py check
if ($LASTEXITCODE) {throw 'Short trial gate or budget check failed'}
$stamp=Get-Date -Format 'yyyyMMdd-HHmmss'
$stdout=Join-Path $localPath "pair-$stamp.log"
$stderr=Join-Path $localPath "pair-$stamp.err"
$job=Start-Process -FilePath $py -ArgumentList '-B -u pair_retry.py run publish' -WorkingDirectory $PSScriptRoot -WindowStyle Hidden -PassThru -RedirectStandardOutput $stdout -RedirectStandardError $stderr
Write-Output "launcher $($job.Id) stdout $stdout stderr $stderr"
