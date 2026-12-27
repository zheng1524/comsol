param([ValidateSet('first','two','all','resume')][string]$Mode='all')
. "$PSScriptRoot\env.ps1"
$owner=Join-Path $dir 'owner.json'
if(Test-Path -LiteralPath $owner){
    $current=Get-Content -LiteralPath $owner -Raw -Encoding UTF8 | ConvertFrom-Json
    if((-not $current.exit) -and (Get-Process -Id $current.pid -ErrorAction SilentlyContinue)){
        Write-Output "Already running PID $($current.pid)"
        return
    }
}
$pause=Join-Path $dir 'PAUSE'
if(Test-Path -LiteralPath $pause){
    if($Mode -ne 'resume'){throw 'Soft pause requested. Use -Mode resume to clear it.'}
    Remove-Item -LiteralPath $pause
}
$stamp=Get-Date -Format 'yyyyMMdd-HHmmss'
$out=Join-Path $dir "$Mode-$stamp.log"
$err=Join-Path $dir "$Mode-$stamp.err"
$job=Start-Process -FilePath $py -ArgumentList '-B','-u','controller.py',$Mode -WorkingDirectory $PSScriptRoot -WindowStyle Hidden -PassThru -RedirectStandardOutput $out -RedirectStandardError $err
Write-Output "launcher $($job.Id) stdout $out stderr $err"
