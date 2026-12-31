$ErrorActionPreference='Stop'
Set-Location -LiteralPath $PSScriptRoot
$python='D:\workplace\crawl002-env\Scripts\python.exe'
$env:MPLCONFIGDIR=Join-Path $PSScriptRoot 'local/mpl'
$env:NUMBA_NUM_THREADS='4'
$env:PYTHONDONTWRITEBYTECODE='1'
$stamp=Get-Date -Format 'yyyyMMdd-HHmmss'
if(!(Test-Path 'results/height_plan.json')){throw 'Missing height checkpoint'}
Start-Process -FilePath $python -WindowStyle Hidden -WorkingDirectory $PSScriptRoot -ArgumentList '-B -u height18.py' -RedirectStandardOutput "local/resume-$stamp.out" -RedirectStandardError "local/resume-$stamp.err" -PassThru
