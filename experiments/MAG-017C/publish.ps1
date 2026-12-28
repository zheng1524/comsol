param([ValidatePattern('^[a-zA-Z0-9_-]+$')][string]$Stage='checkpoint')
$ErrorActionPreference='Stop'
$env:GIT_TERMINAL_PROMPT='0'
$env:GIT_CONFIG_COUNT='2'
$env:GIT_CONFIG_KEY_0='http.version'
$env:GIT_CONFIG_VALUE_0='HTTP/1.1'
$env:GIT_CONFIG_KEY_1='http.postBuffer'
$env:GIT_CONFIG_VALUE_1='134217728'
Set-Location -LiteralPath (Resolve-Path -LiteralPath "$PSScriptRoot\..\..").Path
$ref=git branch --show-current
if($ref -ne 'experiment/mag-017c'){throw 'Unexpected branch'}
if((git remote get-url --push origin) -notmatch '^https://github\.com/zheng1524/comsol(\.git)?$'){throw 'Unexpected push target'}
git merge-base --is-ancestor fed366451c24ecc12d64df9e680eca1bf9031b54 HEAD
if($LASTEXITCODE -ne 0){throw 'Unexpected ancestry'}
$prefix='experiments/MAG-017C'
$outside=@(git diff --cached --name-only | Where-Object {$_ -notlike "$prefix/*"})
if($LASTEXITCODE -ne 0 -or $outside.Count -gt 0){throw 'Unrelated changes staged. Preserved locally.'}
$files=@('common.py','config.json','control.py','controller.py','dry_test.py','offline_test.py','first.py','gauss.py','geometry.py','instrument.py','judge.py','mapping.py','material_change.py','native.py','bootstrap.py','report.py','protocol.json','pullback.py','read_seeds.py','Robot17.java','shape.py','solid.py','surface.py','update.py','verify.py','views.py','env.ps1','publish.ps1','start.ps1','status.ps1','README.md','REPORT.md','TASK_MAG_017C.md','benchmark.py','gate.py','machine.py','supervise.py','transpose_test.py','trust.py','license_check.ps1','.gitattributes','.gitignore','study','figures')
$files=@($files | ForEach-Object {"$prefix/$_"} | Where-Object {Test-Path -LiteralPath $_})
git add -- $files
if($LASTEXITCODE -ne 0){throw 'Staging failed'}
$staged=@(git diff --cached --name-only)
if($LASTEXITCODE -ne 0){throw 'Index unavailable'}
foreach($name in $staged){
    if($name -notin $files -and $name -notmatch '^experiments/MAG-017C/(study/([a-zA-Z0-9_-]+/)?[a-zA-Z0-9_-]+\.(csv|json|npz|sha256)|figures/[a-zA-Z][a-zA-Z0-9_-]*\.(png))$'){throw "Outside delivery list: $name"}
    if((Test-Path -LiteralPath $name) -and ((Get-Item -LiteralPath $name).Length -gt 20MB)){throw "Large artifact: $name"}
}
if($staged.Count -gt 0){
    git diff --cached --check
    if($LASTEXITCODE -ne 0){throw 'Diff check failed'}
    git commit -m "MAG-017C $Stage - B1 six-cycle timing and trust region"
    if($LASTEXITCODE -ne 0){throw 'Commit failed'}
}
$scriptPath='D:\workplace\.codex\Publish-ComsolRun.ps1'
for($tryNum=1;$tryNum -le 3;$tryNum++){
    try {
        if(Test-Path -LiteralPath $scriptPath){
            & 'D:\workplace\.codex\Publish-ComsolRun.ps1' -RepositoryPath (Get-Location).Path
        }else{
            git push --no-follow-tags --set-upstream origin "refs/heads/$($ref):refs/heads/$ref"
            if($LASTEXITCODE -ne 0){throw 'Push failed'}
            $sha=git rev-parse HEAD
            $remote=git ls-remote --exit-code --heads origin "refs/heads/$ref"
            if($LASTEXITCODE -ne 0 -or ($remote -split '\s+')[0] -ne $sha){throw 'SHA mismatch'}
            Write-Output "Verified $ref https://github.com/zheng1524/comsol/commit/$sha"
        }
        $sha=git rev-parse HEAD
        Set-Content -LiteralPath "$PSScriptRoot\local\verified.txt" -Value "$sha $Stage $(Get-Date -Format o)" -Encoding ascii
        break
    }catch{
        if($tryNum -ge 3){throw}
        Write-Output "Attempt $tryNum failed. Retrying an ordinary push."
        Start-Sleep -Seconds (12*$tryNum)
    }
}
