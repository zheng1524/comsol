[CmdletBinding()]
param()
$ErrorActionPreference='Stop'
Set-Location -LiteralPath $PSScriptRoot
$python='D:\workplace\crawl002-env\Scripts\python.exe'
$env:PYTHONPATH='D:\workplace\mag-017c\experiments\MAG-017C\local\deps;D:\workplace\crawl005-deps'
$env:PYTHONUTF8='1'
$env:COMSOL_ROOT='D:\comsol\COMSOL61\Multiphysics'
$env:MPLCONFIGDIR=Join-Path $PSScriptRoot 'local/mpl'
$env:MPLBACKEND='Agg'
$env:NUMBA_NUM_THREADS='4'
$env:PYTHONDONTWRITEBYTECODE='1'
$stamp=Get-Date -Format 'yyyyMMdd-HHmmss'
if(!(Test-Path -LiteralPath 'axis18.json')){throw 'Missing centerline settings'}
$other=Get-CimInstance Win32_Process -Filter "Name='python.exe'" | Where-Object {$_.CommandLine -match '(workflow18|height18|first_axis|axis18)\.py(\s|$)'}
if($other){Write-Output "MAG-018 controller already active. Inspect with Status-MAG018.ps1";return}
& $python -B -c 'import psutil, numpy, scipy, numba, matplotlib, imageio_ffmpeg'
if($LASTEXITCODE){throw 'Check Python dependencies'}
Start-Process -FilePath $python -WindowStyle Hidden -WorkingDirectory $PSScriptRoot -ArgumentList '-B -u axis18.py' -RedirectStandardOutput "local/resume-$stamp.out" -RedirectStandardError "local/resume-$stamp.err" -PassThru
