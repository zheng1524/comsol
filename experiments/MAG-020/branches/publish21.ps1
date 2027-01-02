[CmdletBinding()]
param([ValidateSet('shared','round1','round2','round3','validateA','validateB','validateC','final','progress')][string]$Stage='progress')
$ErrorActionPreference='Stop'
Set-Location -LiteralPath $PSScriptRoot
$repo=(git rev-parse --show-toplevel)
if ((git branch --show-current) -ne 'experiment/mag-020-stable-start' -or (git remote get-url origin) -ne 'https://github.com/zheng1524/comsol.git') {
    throw 'Unexpected repository or branch'
}
if (@(git diff --cached --name-only).Count -gt 0) {throw 'Preserving existing staging area'}
$deliveries=@('results','STATUS.md','animation','figures')
if ($Stage -eq 'final') {$deliveries+='K1.html'}
foreach($p in $deliveries){
    if(Test-Path -LiteralPath $p){git add -- $p;if ($LASTEXITCODE -ne 0) {throw "Could not stage $p"}}
}
$pending=@(git diff --cached --name-only)
if($pending.Count -gt 0){
    if($pending | Where-Object { $_ -cne 'experiments/MAG-020/branches/K1.html' -and ($_ -notmatch '^experiments/MAG-020/branches/(results/|animation/|figures/|STATUS\.md)' -or $_ -notmatch '\.(json|csv|gif|mp4|md|npz|png)$') }){throw 'Unexpected file in staging area'}
    git diff --cached --check
    if($LASTEXITCODE -ne 0){throw 'Staged check failed'}
    git commit -q -m "MAG-020 K1: COMSOL single-robot $Stage evidence"
    if ($LASTEXITCODE -ne 0){throw 'Commit failed'}
}
Set-Location -LiteralPath $repo
$cfg=[int]$env:GIT_CONFIG_COUNT
[Environment]::SetEnvironmentVariable("GIT_CONFIG_KEY_$cfg",'http.postBuffer','Process')
[Environment]::SetEnvironmentVariable("GIT_CONFIG_VALUE_$cfg",'100663296','Process')
$env:GIT_CONFIG_COUNT=[string]($cfg+1)
$env:GIT_TERMINAL_PROMPT='0'
for($i=1;$i -le 3;$i++){
    if($i -eq 2){
        $cfg=[int]$env:GIT_CONFIG_COUNT
        [Environment]::SetEnvironmentVariable("GIT_CONFIG_KEY_$cfg",'http.version','Process')
        [Environment]::SetEnvironmentVariable("GIT_CONFIG_VALUE_$cfg",'HTTP/1.1','Process')
        $env:GIT_CONFIG_COUNT=[string]($cfg+1)
    }
    try{
        if(Test-Path -LiteralPath 'D:\workplace\.codex\Publish-ComsolRun.ps1'){
            & 'D:\workplace\.codex\Publish-ComsolRun.ps1' -RepositoryPath (Get-Location).Path
        }else{
            $ref=git symbolic-ref --quiet HEAD
            git push --no-follow-tags --set-upstream origin "$($ref):$($ref)"
            if ($LASTEXITCODE -ne 0){throw 'Push failed'}
            $remote=git ls-remote --exit-code --heads origin $ref
            if (($remote -split '\s+')[0] -ne (git rev-parse HEAD)){throw 'Remote mismatch'}
            Write-Output "Verified https://github.com/zheng1524/comsol/commit/$(git rev-parse HEAD)"
        }
        break
    }catch{
        if($i -eq 3){throw}
        Start-Sleep -Seconds (8*$i)
    }
}
