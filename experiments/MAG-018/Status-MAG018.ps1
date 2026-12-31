[CmdletBinding()]
param()
$ErrorActionPreference='Stop'
Set-Location -LiteralPath $PSScriptRoot
function Read-Mag018Record([string]$FileName) {
    if(Test-Path -LiteralPath $FileName) {Get-Content -LiteralPath $FileName -Raw -Encoding UTF8 | ConvertFrom-Json}
}
$ctrl=Read-Mag018Record 'local/controller.json'
$state=Read-Mag018Record 'local/state.json'
$supervisor=$null
if($ctrl){$supervisor=Get-CimInstance Win32_Process -Filter "ProcessId = $($ctrl.pid)" -ErrorAction SilentlyContinue}
$running=$supervisor -and $supervisor.CommandLine -match '(workflow18|height18|first_axis|axis18)\.py'
[pscustomobject]@{controller=$running;process=$ctrl.pid;stage=$state.text;lastTransition=$state.time;branch=(git branch --show-current)} | Format-List
$cases=@(Get-ChildItem -LiteralPath 'results/native' -Filter '*.json' | ForEach-Object {
    $case=$_.BaseName
    $spec=(Read-Mag018Record $_.FullName).spec
    $m=Read-Mag018Record "results/metrics/$case.json"
    $job=Read-Mag018Record "local/native/$case/worker.json"
    $status=if($case -in 'W05','W06' -and (Test-Path 'axis18.json')){'superseded'}else{'prepared'}
    $last=$null
    if($m){
        if($m.solved){$status=$m.score.mode;$last=$spec.end_ms}
        else{$status='failed'}
    } elseif($job){
        $proc=Get-Process -Id $job.pid -ErrorAction SilentlyContinue
        if($proc -and $proc.Name -eq 'comsolbatch' -and [math]::Abs(([datetimeoffset]$proc.StartTime).ToUnixTimeMilliseconds()/1000-$job.birth) -lt 1){
            $status='running'
            $lines=Get-Content -LiteralPath "local/native/$case/batch.log" -Tail 100 -Encoding 936 -ErrorAction SilentlyContinue
            foreach($line in $lines){
                if($line -match '^\s*\d+\s+([\d.Ee+-]+)\s+[\d.Ee+-]+\s+'){
                    $last=[math]::Round([double]$Matches[1]*1000,4)
                }
            }
        } else {$status='check exit'}
    }
    [pscustomobject]@{id=$case;level=$spec.level;height=$spec.rig.h;magX=$spec.rig.x;magZ=$spec.rig.z;status=$status;ms=$last;end_ms=$spec.end_ms;
        X=if($m.solved){'{0:F5}' -f $m.score.bx}
        Z=if($m.solved){'{0:F5}' -f $m.score.bz}
        peak=if($m.solved){[math]::Round($m.peak,2)}
        issue=($m.fail -join ',')}
})
$cases | Format-Table -AutoSize
foreach($b in 'A','B'){
    $item=Read-Mag018Record "results/branch_$b.json"
    if($item){Write-Output "$b  attempts $($item.iteration)  accepted $($item.accepted -join ', ')  parent $($item.parent)"}
}
$tracking=git rev-parse --verify refs/remotes/origin/experiment/mag-018-selectivity
if($tracking){Write-Output "Local tracking reference  $tracking"}
