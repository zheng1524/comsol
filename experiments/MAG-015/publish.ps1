param([ValidateSet('front','final')][string]$Phase)
$ErrorActionPreference = 'Stop'
$env:GIT_TERMINAL_PROMPT='0'
# Process-local transport setting, shared with the workspace publication script.
$env:GIT_CONFIG_COUNT='1'
$env:GIT_CONFIG_KEY_0='http.version'
$env:GIT_CONFIG_VALUE_0='HTTP/1.1'
Set-Location -LiteralPath (Resolve-Path (Join-Path $PSScriptRoot '..\..')).Path
$ref='experiment/mag-015-algorithm'
$base='2b73e5b7231bf7b3b395f6b1d829be05c3f626e4'
if ((git branch --show-current) -ne $ref) { throw 'Wrong branch' }
if ((git remote get-url origin) -ne 'https://github.com/zheng1524/comsol.git') { throw 'Wrong origin' }
git merge-base --is-ancestor $base HEAD
if ($LASTEXITCODE) {throw 'Wrong starting point'}
$dir='experiments/MAG-015'
$paths=@(git diff --cached --name-only)
if ($LASTEXITCODE -or $paths.Count) {throw 'Unexpected pre-existing index changes'}
$tracked=@(git diff --name-only "$base..HEAD")
if ($LASTEXITCODE -or @($tracked | Where-Object {$_ -notlike "$dir/*"}).Count) { throw 'Unrelated branch changes' }
$files=@(git ls-files --cached --others --exclude-standard -- $dir)
if ($LASTEXITCODE) {throw 'Could not list new files'}
$tops=@('.gitignore','METHOD.md','README.md','Robot15.java','TASK_MAG_015.md','common.py','config.json','controller.py','figures15.py','film.py','geometry.py','judge.py','mapping.py','material.py','measure.py','mechanics.py','moves.py','native.py','optimize.py','preflight.py','protocol.json','publish.ps1','queue_test.py','report.py','screen.py','sensitivity.py','solid.py','start.ps1','status.ps1','surface.py','verify.py')
foreach($f in $files) {
    $relative=$f.Substring($dir.Length+1)
    if ($relative -notin $tops -and $relative -notmatch '^(figures|study)/'){throw "Out of scope $relative"}
    if ($f -notmatch '^experiments/MAG-015/((figures|study)/[a-zA-Z0-9_./+\-]+\.(md|png|gif|json|npz|csv)|[a-zA-Z0-9_\-]+\.(md|py|ps1|java|json)|\.gitignore)$') { throw "Unexpected path $f" }
}
foreach ($f in $files) {
    if ((Get-Item -LiteralPath $f).Length -gt 16MB) {throw "Oversize artifact $f"}
}
git add -- $dir
if ($LASTEXITCODE) {throw 'Staging failed'}
git diff --cached --quiet
if ($LASTEXITCODE -eq 1) {
    git commit -q -m "MAG-015 $Phase - COMSOL assembly, measured directions and constrained design" -- $dir
    if ($LASTEXITCODE) {throw 'Commit failed'}
} elseif ($LASTEXITCODE) {throw 'Unable to inspect index'}
if(Test-Path -LiteralPath 'D:\workplace\.codex\Publish-ComsolRun.ps1'){
    & 'D:\workplace\.codex\Publish-ComsolRun.ps1' -RepositoryPath (Get-Location).Path
} else {git push --no-follow-tags --set-upstream origin ("refs/heads/"+$ref+":refs/heads/"+$ref)}
if ($LASTEXITCODE) {throw 'Publication failed'}
$sha=git rev-parse HEAD
$remote=git ls-remote --exit-code --heads origin "refs/heads/$ref"
if ($LASTEXITCODE -or ($remote -split '\s+')[0] -ne $sha) {throw 'Remote mismatch'}

$required=@('README.md','Robot15.java','protocol.json','study/frozen.json','study/checks/impact.json','study/runs/sensitivity.json','study/screening.csv','study/selection.json','study/budget.json','study/moves.csv','study/plans/R1_directions.json')
foreach($f in 'study/outcomes.csv','study/credits.csv','study/cycles.csv','study/checks/baseline.json','study/tracks/baseline.npz','study/stop.json','study/end.json','study/plans/R1_prediction.json','study/plans/R1_decision.json','study/plans/R2_decision.json','figures/replay.gif'){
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
git -C $tmp fetch -q --no-tags --depth=1 --filter=blob:none origin "refs/heads/$ref"
if($LASTEXITCODE -or (git -C $tmp rev-parse FETCH_HEAD) -ne $sha) {throw 'Fetch mismatch'}
$tree=git rev-parse "HEAD:$dir"
if((git -C $tmp rev-parse "FETCH_HEAD:$dir") -ne $tree){throw 'Tree readback failed'}
$checked=[ordered]@{}
foreach($file in $required) {
    $blob=git -C $tmp rev-parse ("FETCH_HEAD:$dir/$file")
    if($LASTEXITCODE -or $blob -ne (git rev-parse "HEAD:$dir/$file")) {throw "Readback failed $file"}
    $checked[$file]=$blob
}
$payload=@($checked.Values | git -C $tmp cat-file --batch-check)
if($LASTEXITCODE -or $payload.Count -ne $required.Count -or @($payload | Where-Object {$_ -notmatch ' blob [1-9]'}).Count) {throw 'Missing remote contents'}
$receipt=[ordered]@{sha=$sha;tree=$tree;phase=$Phase;branch=$ref;at=(Get-Date -Format o);objects=$checked;downloaded=$payload}
$receipt | ConvertTo-Json -Depth 4 | Set-Content -LiteralPath (Join-Path $PSScriptRoot "local\verified-$Phase.json") -Encoding UTF8
Write-Output "Read back verified payload at $sha"
