param([ValidateSet('terminals','finish','watch')][string]$Mode='terminals')
$ErrorActionPreference='Stop'
Set-Location -LiteralPath $PSScriptRoot
$env:PYTHONUTF8='1'
$env:PYTHONPATH='D:\workplace\crawl005-deps'
$env:OPENBLAS_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
$env:MKL_NUM_THREADS='1'
$py='D:\workplace\crawl002-env\Scripts\python.exe'
$dir=Join-Path $PSScriptRoot 'local'
if(-not (Test-Path -LiteralPath $dir)){New-Item -Path $dir -ItemType Directory|Out-Null}
$stamp=Get-Date -Format 'yyyyMMdd-HHmmss'
$out=Join-Path $dir "$Mode-$stamp.log"
$err=Join-Path $dir "$Mode-$stamp.err"
$param=if($Mode -eq 'terminals'){'-B -u native.py T8,mixed-longfield,.96 T4,mixed-longfield,.48'}else{"-B -u controller.py $Mode"}
$job=Start-Process -FilePath $py -ArgumentList $param -WorkingDirectory $PSScriptRoot -WindowStyle Hidden -PassThru -RedirectStandardOutput $out -RedirectStandardError $err
Write-Output "launcher $($job.Id) stdout $out stderr $err"
