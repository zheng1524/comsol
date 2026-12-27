param([ValidateSet('front','prediction','final')][string]$Phase)
$ErrorActionPreference = 'Stop'
$env:GIT_TERMINAL_PROMPT='0'
# Process-local transport setting, shared with the workspace publication script.
$env:GIT_CONFIG_COUNT='1'
$env:GIT_CONFIG_KEY_0='http.version'
$env:GIT_CONFIG_VALUE_0='HTTP/1.1'
Set-Location -LiteralPath (Resolve-Path (Join-Path $PSScriptRoot '..\..')).Path
$ref='experiment/mag-016-adjoint'
$base='99b180f5b07ee9a45f12646557166ab4a54d5d62'
if ((git branch --show-current) -ne $ref) { throw 'Wrong branch' }
if ((git remote get-url origin) -ne 'https://github.com/zheng1524/comsol.git') { throw 'Wrong origin' }
git merge-base --is-ancestor $base HEAD
if ($LASTEXITCODE) {throw 'Wrong starting point'}
$dir='experiments/MAG-016'
$paths=@(git diff --cached --name-only)
if ($LASTEXITCODE -or $paths.Count) {throw 'Unexpected pre-existing index changes'}
$tracked=@(git diff --name-only "$base..HEAD")
if ($LASTEXITCODE -or @($tracked | Where-Object {$_ -notlike "$dir/*"}).Count) { throw 'Unrelated branch changes' }
# Generate the last README with the same on-disk source that is being archived.
if($Phase -eq 'final' -and (Test-Path -LiteralPath "$dir/study/material_change.json")){
    $env:PYTHONUTF8='1'
    $env:PYTHONPATH='D:\workplace\crawl005-deps'
    & 'D:\workplace\crawl002-env\Scripts\python.exe' -B "$dir/report.py" final
    if($LASTEXITCODE){throw 'Unable to regenerate material and motion report'}
}
$files=@(git ls-files --cached --others --exclude-standard -- $dir)
if ($LASTEXITCODE) {throw 'Could not list new files'}
$tops=@('.gitignore','METHOD.md','README.md','Robot16.java','TASK_MAG_016.md','common.py','config.json','controller.py','figures.py','geometry.py','judge.py','mapping.py','native.py','preflight.py','protocol.json','publish.ps1','report.py','solid.py','start.ps1','status.ps1','surface.py','verify.py','control.py','instrument.py','first.py','gauss.py','diagnose.py','pullback.py','shape.py','update.py','evidence.py','smoke.py','material_change.py','grid_check.py')
foreach($f in $files) {
    $relative=$f.Substring($dir.Length+1)
    if ($relative -notin $tops -and $relative -notmatch '^(figures|study)/'){throw "Out of scope $relative"}
    if ($f -notmatch '^experiments/MAG-016/((figures|study)/[a-zA-Z0-9_./+\-]+\.(md|png|gif|json|npz|csv)|[a-zA-Z0-9_\-]+\.(md|py|ps1|java|json)|\.gitignore)$') { throw "Unexpected path $f" }
}
foreach ($f in $files) {
    if ((Get-Item -LiteralPath $f).Length -gt 16MB) {throw "Oversize artifact $f"}
}
git add -- $dir
if ($LASTEXITCODE) {throw 'Staging failed'}
git diff --cached --check
if ($LASTEXITCODE) {throw 'Whitespace check failed'}
git diff --cached --quiet
if ($LASTEXITCODE -eq 1) {
    git commit -q -m "MAG-016 $Phase - native transient adjoint and constrained S00 shape update" -- $dir
    if ($LASTEXITCODE) {throw 'Commit failed'}
} elseif ($LASTEXITCODE) {throw 'Unable to inspect index'}
if(Test-Path -LiteralPath 'D:\workplace\.codex\Publish-ComsolRun.ps1'){
    & 'D:\workplace\.codex\Publish-ComsolRun.ps1' -RepositoryPath (Get-Location).Path
} else {git push --no-follow-tags --set-upstream origin ("refs/heads/"+$ref+":refs/heads/"+$ref)}
if ($LASTEXITCODE) {throw 'Publication failed'}
$sha=git rev-parse HEAD
for($trial=0; $trial -lt 4; $trial++) {
    $remote=git ls-remote --exit-code --heads origin "refs/heads/$ref"
    if(-not $LASTEXITCODE){break}
    Start-Sleep -Seconds (6+3*$trial)
}
if ($LASTEXITCODE -or ($remote -split '\s+')[0] -ne $sha) {throw 'Remote mismatch'}

$required=@('README.md','TASK_MAG_016.md','Robot16.java','protocol.json','study/checks/d09.json','study/runs/d08.json','study/diagnostics/d09.json','study/diagnostics/d07.json','study/preflight.json','study/budget.json','control.py','shape.py','pullback.py','first.py')
foreach($f in 'study/summary.json','study/step_check.json','study/checks/cores_grid.json','study/step_protocol.json','study/material_change.csv','study/table_contributions.csv','study/end.json','study/outcomes.csv','study/prediction.json','study/adjoint/T4.npz','study/adjoint/T8.npz','study/checks/T8.json','study/gradient.npz','figures/surfaces.png','figures/motion.png','study/checks/shell_plus.json','study/checks/shell_minus.json','study/checks/cores_plus.json','study/checks/cores_minus.json','study/checks/joint_plus.json','study/checks/joint_minus.json'){
    if("$dir/$f" -in $files){$required+=$f}
}
# Fresh object store, request only this commit's trees, then download the key blobs.
$tmp=Join-Path $PSScriptRoot "local\receipt-$Phase-$($sha.Substring(0,10))"
if (-not (Test-Path -LiteralPath $tmp)) {
    git init -q --bare $tmp
    if($LASTEXITCODE) { throw 'Readback repository failed' }
    git -C $tmp remote add origin (git remote get-url origin)
    git -C $tmp config remote.origin.promisor true
    git -C $tmp config remote.origin.partialclonefilter blob:none
}
for($trial=0; $trial -lt 5; $trial++) {
    git -C $tmp fetch -q --no-tags --depth=1 --filter=blob:none origin "refs/heads/$ref"
    if(-not $LASTEXITCODE){break}
    Start-Sleep -Seconds (6+3*$trial)
}
if($LASTEXITCODE -or (git -C $tmp rev-parse FETCH_HEAD) -ne $sha) {throw 'Fetch mismatch'}
$tree=git rev-parse "HEAD:$dir"
if((git -C $tmp rev-parse "FETCH_HEAD:$dir") -ne $tree){throw 'Tree readback failed'}
$checked=[ordered]@{}
foreach($file in $required) {
    $blob=git -C $tmp rev-parse ("FETCH_HEAD:$dir/$file")
    if($LASTEXITCODE -or $blob -ne (git rev-parse "HEAD:$dir/$file")) {throw "Readback failed $file"}
    $checked[$file]=$blob
}
# Prefetch all named blobs in a single protocol exchange on a partial-clone remote.
for($retry=0; $retry -lt 4; $retry++) {
    $want=@($checked.Values)
    git -C $tmp -c fetch.negotiationAlgorithm=noop -c protocol.version=2 fetch --refetch --filter=blob:none --quiet --no-write-fetch-head --no-tags --no-recurse-submodules origin @want
    if(-not $LASTEXITCODE){break}
    Start-Sleep -Seconds (4+3*$retry)
}
$payload=@($checked.Values | git -C $tmp cat-file --batch-check)
if($LASTEXITCODE -or $payload.Count -ne $required.Count -or @($payload | Where-Object {$_ -notmatch ' blob [1-9]'}).Count) {throw 'Missing remote contents'}
$receipt=[ordered]@{sha=$sha;tree=$tree;phase=$Phase;branch=$ref;at=(Get-Date -Format o);objects=$checked;downloaded=$payload}
$receipt | ConvertTo-Json -Depth 4 | Set-Content -LiteralPath (Join-Path $PSScriptRoot "local\verified-$Phase.json") -Encoding UTF8
Write-Output "Read back verified payload at $sha"
