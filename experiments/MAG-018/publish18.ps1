[CmdletBinding()]
param([string]$Stage='progress')
$ErrorActionPreference='Stop'
Set-Location -LiteralPath $PSScriptRoot
$repo=(git rev-parse --show-toplevel)
$branch=(git branch --show-current)
if ($branch -ne 'experiment/mag-018-selectivity' -or (git remote get-url origin) -ne 'https://github.com/zheng1524/comsol.git') { throw 'unexpected repository' }
if ($Stage -notin @('field','parent','gradients','branch','validation','final','review')) {throw 'unexpected stage'}
$index=@(git diff --cached --name-only)
if ($index.Count -gt 0) {throw 'unrelated staging area may exist'}
foreach($item in @('results','figures','README.md','SELECTIVITY.md','animation','protocol.json','RUN.md')){
    if(Test-Path -LiteralPath $item){git add -- $item;if($LASTEXITCODE -ne 0){throw "stage error $item"}}
}
$pending=@(git diff --cached --name-only)
if($pending.Count -gt 0){
    $bad=$pending |Where-Object {$_ -notmatch '^experiments/MAG-018/(results/|figures/|animation/|README.md|SELECTIVITY.md|protocol.json|RUN.md)' -or $_ -match '\.(log|mph|class|part|tmp|exe|dll)$'}
    if($bad){throw 'unexpected file'}
    git diff --cached --check
    if($LASTEXITCODE -ne 0){throw 'index check failed'}
    git commit -q -m "MAG-018: audited COMSOL $Stage evidence"
    if($LASTEXITCODE -ne 0){throw 'commit failed'}
}
Set-Location -LiteralPath $repo
$env:GIT_CONFIG_COUNT='1'
$env:GIT_CONFIG_KEY_0='http.postBuffer'
$env:GIT_CONFIG_VALUE_0='67108864'
$publish=Join-Path (Split-Path -Parent (Get-Location).Path) '.codex/Publish-ComsolRun.ps1'
if(Test-Path -LiteralPath $publish){& $publish -RepositoryPath (Get-Location).Path}
else {
    git push --no-follow-tags origin "refs/heads/$($branch):refs/heads/$branch"
    if($LASTEXITCODE -ne 0){throw 'push failed'}
    $remote=(git ls-remote --exit-code --heads origin "refs/heads/$branch")
    if(($remote -split '\s+')[0] -ne (git rev-parse HEAD)){throw 'remote mismatch'}
    Write-Output "Verified $(git rev-parse HEAD)"
}
