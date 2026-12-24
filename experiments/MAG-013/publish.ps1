param([ValidateSet('front','final')][string]$Phase)
$ErrorActionPreference = 'Stop'
$env:GIT_TERMINAL_PROMPT='0'
Set-Location -LiteralPath (Resolve-Path (Join-Path $PSScriptRoot '..\..')).Path
$ref='experiment/mag-013-gradient-guided'
$base='e1edf2f58e9c4a416fcf7d4d510c844bc9a47abe'
if ((git branch --show-current) -ne $ref) { throw 'Wrong branch' }
if ((git remote get-url origin) -ne 'https://github.com/zheng1524/comsol.git') { throw 'Wrong origin' }
git merge-base --is-ancestor $base HEAD
if ($LASTEXITCODE) {throw 'Wrong starting point'}
$dir='experiments/MAG-013'
$paths=@(git diff --cached --name-only)
if ($LASTEXITCODE -or $paths.Count) {throw 'Unexpected pre-existing index changes'}
$tracked=@(git diff --name-only "$base..HEAD")
if ($LASTEXITCODE -or @($tracked | Where-Object {$_ -notlike "$dir/*"}).Count) { throw 'Unrelated branch changes' }
$files=@(git ls-files --others --exclude-standard -- $dir)
if ($LASTEXITCODE) {throw 'Could not list new files'}
foreach($f in $files) {
    if ($f -notmatch '^experiments/MAG-013/((figures|study|next_start)/[a-zA-Z0-9_./+\-]+\.(md|png|gif|json|npz|csv)|[a-zA-Z0-9_\-]+\.(md|py|ps1|json)|\.gitignore)$') { throw "Unexpected path $f" }
}
git add -- $dir
if ($LASTEXITCODE) {throw 'Staging failed'}
git diff --cached --quiet
if ($LASTEXITCODE -eq 1) {
    git commit -q -m "MAG-013 $Phase - verified multi-output sensitivities, motion tests and restartable fields" -- $dir
    if ($LASTEXITCODE) {throw 'Commit failed'}
} elseif ($LASTEXITCODE) {throw 'Unable to inspect index'}
& 'D:\workplace\.codex\Publish-ComsolRun.ps1' -RepositoryPath (Get-Location).Path
if ($LASTEXITCODE) {throw 'Publication failed'}
$sha=git rev-parse HEAD
$remote=git ls-remote --exit-code --heads origin "refs/heads/$ref"
if ($LASTEXITCODE -or ($remote -split '\s+')[0] -ne $sha) {throw 'Remote mismatch'}
$required=@('README.md','study/archive.md','study/frozen.json','study/plans/3163_019_verified.json','study/verified.json','study/tests/3163_019_A.json')
if($Phase -eq 'final') { $required += @('next_start/selection.json','next_start/rule.json','figures/motion019.gif','figures/motion037.gif') }
foreach($file in $required) {
    $blob=git rev-parse ("${sha}:$dir/$file")
    if($LASTEXITCODE -or $blob -ne (git hash-object -- "$dir/$file")) {throw "Readback failed $file"}
}
Write-Output "Read back verified payload at $sha"
