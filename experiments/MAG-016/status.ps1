$ErrorActionPreference='Stop'
Set-Location -LiteralPath $PSScriptRoot
$ledger=Get-Content 'study\budget.json' -Raw -Encoding UTF8 |ConvertFrom-Json
$start=[DateTimeOffset]::FromUnixTimeSeconds([long]$ledger.epoch)
Write-Output ("Remaining {0:N1} min  |  stop {1}" -f (($start.AddSeconds($ledger.limit)-[DateTimeOffset]::Now).TotalMinutes),$start.AddSeconds($ledger.limit).ToLocalTime())
foreach($f in ('watch','owner','status')){
    if(Test-Path "local\$f.json"){Get-Content "local\$f.json" -Encoding UTF8 |Write-Output}
}
foreach($x in $ledger.items){
    $time='';$file="local\$($x.label)_time.json"
    if(Test-Path -LiteralPath $file){
        $arr=(Get-Content -LiteralPath $file -Encoding UTF8 -Raw|ConvertFrom-Json)
        $time=" Step=$($arr[-1][1])  t=$($arr[-1][2]) s"
    }
    Write-Output ("{0,-12} {1,-10} {2,6:N1} min {3}" -f $x.label,$x.state,($x.seconds/60),$time)
}
git status -sb
