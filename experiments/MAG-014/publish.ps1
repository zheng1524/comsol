param([ValidateSet('front','final')][string]$Phase)
$ErrorActionPreference = 'Stop'
$env:GIT_TERMINAL_PROMPT='0'
# Process-local transport setting, shared with the workspace publication script.
$env:GIT_CONFIG_COUNT='1'
$env:GIT_CONFIG_KEY_0='http.version'
$env:GIT_CONFIG_VALUE_0='HTTP/1.1'
Set-Location -LiteralPath (Resolve-Path (Join-Path $PSScriptRoot '..\..')).Path
$ref='experiment/mag-014-motion-coordinates'
$base='c95e70d1b566f0f7c8f65a7567ec7f336b5f474a'
if ((git branch --show-current) -ne $ref) { throw 'Wrong branch' }
if ((git remote get-url origin) -ne 'https://github.com/zheng1524/comsol.git') { throw 'Wrong origin' }
git merge-base --is-ancestor $base HEAD
if ($LASTEXITCODE) {throw 'Wrong starting point'}
$dir='experiments/MAG-014'
$paths=@(git diff --cached --name-only)
if ($LASTEXITCODE -or $paths.Count) {throw 'Unexpected pre-existing index changes'}
$tracked=@(git diff --name-only "$base..HEAD")
if ($LASTEXITCODE -or @($tracked | Where-Object {$_ -notlike "$dir/*"}).Count) { throw 'Unrelated branch changes' }
$files=@(git ls-files --others --exclude-standard -- $dir)
if ($LASTEXITCODE) {throw 'Could not list new files'}
foreach($f in $files) {
    if ($f -notmatch '^experiments/MAG-014/((figures|study|next_start)/[a-zA-Z0-9_./+\-]+\.(md|png|gif|json|npz|csv)|[a-zA-Z0-9_\-]+\.(md|py|ps1|java|json)|\.gitignore)$') { throw "Unexpected path $f" }
}
foreach ($f in $files) {
    if ((Get-Item -LiteralPath $f).Length -gt 16MB) {throw "Oversize artifact $f"}
}
git add -- $dir
if ($LASTEXITCODE) {throw 'Staging failed'}
git diff --cached --quiet
if ($LASTEXITCODE -eq 1) {
    git commit -q -m "MAG-014 $Phase - COMSOL landing diagnosis and matched 8T retry" -- $dir
    if ($LASTEXITCODE) {throw 'Commit failed'}
} elseif ($LASTEXITCODE) {throw 'Unable to inspect index'}
& 'D:\workplace\.codex\Publish-ComsolRun.ps1' -RepositoryPath (Get-Location).Path
if ($LASTEXITCODE) {throw 'Publication failed'}
$sha=git rev-parse HEAD
$remote=git ls-remote --exit-code --heads origin "refs/heads/$ref"
if ($LASTEXITCODE -or ($remote -split '\s+')[0] -ne $sha) {throw 'Remote mismatch'}

$required=@('README.md','study/screen.csv','study/budget.json','study/trials.csv','study/discovery/sealed.json','study/pair.csv','next_start/selection.json')
if ($Phase -eq 'final' -and (Test-Path -LiteralPath "$dir/study/comsol/landing/gate.json")) {
    $required+=@('study/comsol/decision.json','study/comsol/landing/gate.json','study/comsol/landing/shorts.csv','study/comsol/landing/model.json','study/comsol/landing/original_error.json','study/comsol/landing/vertex_audit.json','study/comsol/landing/solver_steps.csv','study/comsol/landing/local_motion.csv','LANDING.md')
    foreach ($key in 'study/comsol/landing/reduced_steps.csv','figures/stability.png','figures/impact.png','figures/pair.png') {
        if(Test-Path -LiteralPath "$dir/$key"){ $required+=$key }
    }
    foreach ($r in 'recheck_3163_019','recheck_3163_019_A') {
        if(Test-Path -LiteralPath "$dir/study/comsol/$r.json"){ $required+="study/comsol/$r.json" }
    }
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
$checked=[ordered]@{}
foreach($file in $required) {
    $blob=git -C $tmp rev-parse ("FETCH_HEAD:$dir/$file")
    if($LASTEXITCODE -or $blob -ne (git hash-object -- "$dir/$file")) {throw "Readback failed $file"}
    $checked[$file]=$blob
}
$payload=@($checked.Values | git -C $tmp cat-file --batch-check)
if($LASTEXITCODE -or $payload.Count -ne $required.Count -or @($payload | Where-Object {$_ -notmatch ' blob [1-9]'}).Count) {throw 'Missing remote contents'}
$receipt=[ordered]@{sha=$sha;phase=$Phase;branch=$ref;at=(Get-Date -Format o);objects=$checked;downloaded=$payload}
$receipt | ConvertTo-Json -Depth 4 | Set-Content -LiteralPath (Join-Path $PSScriptRoot "local\verified-$Phase.json") -Encoding UTF8
Write-Output "Read back verified payload at $sha"
