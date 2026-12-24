param([ValidateSet('front','final')][string]$Phase)
$ErrorActionPreference = 'Stop'
$env:GIT_TERMINAL_PROMPT='0'
Set-Location -LiteralPath (Resolve-Path (Join-Path $PSScriptRoot '..\..')).Path
$ref='experiment/mag-012-morphology'
$base='51f87fc35cd618a84ed398754e2906643d7275f5'
if ((git branch --show-current) -ne $ref) { throw 'Wrong branch' }
if ((git remote get-url origin) -ne 'https://github.com/zheng1524/comsol.git') { throw 'Wrong origin' }
git merge-base --is-ancestor $base HEAD
if ($LASTEXITCODE) {throw 'Wrong starting point'}
$dir='experiments/MAG-012'
$paths=@(git diff --cached --name-only)
if ($LASTEXITCODE -or $paths.Count) {throw 'Unexpected pre-existing index changes'}
$tracked=@(git diff --name-only "$base..HEAD")
if ($LASTEXITCODE -or @($tracked | Where-Object {$_ -notlike "$dir/*"}).Count) { throw 'Unrelated branch changes' }
$files=@(git ls-files --others --exclude-standard -- $dir)
if ($LASTEXITCODE) {throw 'Could not list new files'}
foreach($f in $files) {
    if ($f -notmatch '^experiments/MAG-012/((brief|figures|study)/[a-zA-Z0-9_./+\-]+\.(md|png|gif|json|npz|csv)|[a-zA-Z0-9_\-]+\.(md|py|ps1|json)|\.gitignore)$') { throw "Unexpected path $f" }
}
git add -- $dir
if ($LASTEXITCODE) {throw 'Staging failed'}
git diff --cached --quiet
if ($LASTEXITCODE -eq 1) {
    git commit -q -m "MAG-012 $Phase - audited morphology, measured motion and dual-surface decisions" -- $dir
    if ($LASTEXITCODE) {throw 'Commit failed'}
} elseif ($LASTEXITCODE) {throw 'Unable to inspect index'}
& 'D:\workplace\.codex\Publish-ComsolRun.ps1' -RepositoryPath (Get-Location).Path
if ($LASTEXITCODE) {throw 'Publication failed'}
$sha=git rev-parse HEAD
$remote=git ls-remote --exit-code --heads origin "refs/heads/$ref"
if ($LASTEXITCODE -or ($remote -split '\s+')[0] -ne $sha) {throw 'Remote mismatch'}
foreach($file in 'README.md','figures/overview.png','figures/nominal.gif','study/quarters.csv','study/verified.json') {
    $blob=git rev-parse ("${sha}:$dir/$file")
    if($LASTEXITCODE -or $blob -ne (git hash-object -- "$dir/$file")) {throw "Readback failed $file"}
}
Write-Output "Read back verified payload at $sha"
