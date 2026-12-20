$ErrorActionPreference='Stop'
Set-Location -LiteralPath $PSScriptRoot
$rows=@(Get-ChildItem -Path 'results/attempts/*.json'|Sort-Object Name|ForEach-Object {Get-Content -LiteralPath $_.FullName -Raw -Encoding UTF8|ConvertFrom-Json})
$rows | Select-Object -Last 9 attempt_id,state,seconds,cpu,frames,S,stable | Format-Table -AutoSize
$started=@($rows|Where-Object {$_.state -eq 'started'})
$used=($rows|Measure-Object -Property seconds -Sum).Sum
$reserved=($started|Measure-Object -Property reserve -Sum).Sum
Write-Output ("{0} forward starts, {1:N1} s used, {2:N1} s reserved / 36000" -f @($rows|Where-Object {$_.forward}).Count,$used,$reserved)
foreach($r in $started){
  $path=Join-Path 'local' $r.attempt_id
  Write-Output $path
  if(Test-Path -LiteralPath "$path/batch.log"){
    Get-Content -LiteralPath "$path/batch.log" -Tail 5|ForEach-Object {$_.Substring(0,[math]::Min(115,$_.Length))}
  }
}
if(Test-Path -LiteralPath 'results/status.json'){Get-Content -LiteralPath 'results/status.json' -Raw -Encoding UTF8}
