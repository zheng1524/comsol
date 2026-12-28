$ErrorActionPreference='Stop'
Set-Location -LiteralPath $PSScriptRoot
$path='.\study\budget.json'
if(-not (Test-Path -LiteralPath $path)){Write-Output "Not started"; return}
$book=Get-Content -Raw -Encoding UTF8 -LiteralPath $path | ConvertFrom-Json
$deadline=[DateTimeOffset]::FromUnixTimeSeconds([int64][math]::Floor($book.epoch+28800)).ToLocalTime()
Write-Output "$($book.items.Count)/18 | stop dispatch at $deadline"
$book.items|Select-Object label,branch,np,state,at,end |Format-Table -AutoSize
foreach ($item in $book.items) {
    if($item.state -ne 'reserved'){continue}
    $p=".\local\batch\$($item.label)\progress.json"
    if(Test-Path -LiteralPath $p){
        $t=Get-Content -Raw -Encoding utf8 -LiteralPath $p|ConvertFrom-Json
        if(-not $t.point.step){
            $path=".\local\batch\$($item.label)\batch.log"
            $last=Get-Content -LiteralPath $path -Tail 150 | Where-Object {$_ -match '^\s*\d+\s+[\d.eE+-]+\s+[\d.eE+-]+\s+'} | Select-Object -Last 1
            if($last){$fields=$last.Trim() -split '\s+'; $t.point=[pscustomobject]@{step=$fields[0];ms=[math]::Round(1000*[double]$fields[1],4)}}
        }
        Write-Output "$($item.label) $($t.at) | step $($t.point.step) | $($t.point.ms) ms | $($t.cores) cores | peak $([math]::Round($t.sample[2])) MiB"
    }
}
foreach($item in '.\local\owner.json','.\local\status.json','.\study\branches.json','.\local\verified.txt'){
    if(Test-Path -LiteralPath $item){ Get-Content -LiteralPath $item -Encoding UTF8 }
}
if(Test-Path -LiteralPath '.\local\PAUSE'){Write-Output 'Pause requested'}
