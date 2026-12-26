$ErrorActionPreference='Stop'
Set-Location -LiteralPath $PSScriptRoot
$env:PYTHONUTF8='1'
$env:PYTHONPATH='D:\workplace\crawl005-deps'
$env:OPENBLAS_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
$env:MKL_NUM_THREADS='1'
$py='D:\workplace\crawl002-env\Scripts\python.exe'
$home15=Join-Path $PSScriptRoot 'local'
if(-not (Test-Path -LiteralPath $home15)){throw 'Use the original experimental workspace and budget'}
foreach($f in @((Join-Path $home15 'owner.json'))+@(Get-ChildItem -Path "$home15\*\pid.json" -File | ForEach-Object FullName)){
    if(Test-Path -LiteralPath $f){
        $v=Get-Content -LiteralPath $f -Encoding utf8 -Raw|ConvertFrom-Json
        if(-not $v.exit -and (Get-Process -Id $v.pid -ErrorAction SilentlyContinue)){throw "Active study PID $($v.pid)"}
    }
}
& $py -B controller.py check
if($LASTEXITCODE){throw 'Preflight failed'}
$stamp=Get-Date -Format 'yyyyMMdd-HHmmss'
$out=Join-Path $home15 "queue-$stamp.log"
$err=Join-Path $home15 "queue-$stamp.err"
$job=Start-Process -FilePath $py -ArgumentList '-B -u controller.py run' -WorkingDirectory $PSScriptRoot -WindowStyle Hidden -PassThru -RedirectStandardOutput $out -RedirectStandardError $err
Write-Output "launcher $($job.Id) stdout $out stderr $err"
