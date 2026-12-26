$ErrorActionPreference='Stop'
Set-Location -LiteralPath $PSScriptRoot
$state=Get-Content local\status.json -Raw -Encoding UTF8|ConvertFrom-Json
$book=Get-Content study\budget.json -Raw -Encoding UTF8|ConvertFrom-Json
$controller=Get-Content local\owner.json -Raw|ConvertFrom-Json
$current=[DateTimeOffset]::Now.ToUnixTimeSeconds()
$left=[math]::Max(0,$book.limit-($current-$book.epoch))
$full=@($book.items|Where-Object kind -eq 'full')
$short=@($book.items|Where-Object kind -eq 'short')
Write-Output "stage $($state.state)   PID $($controller.pid)   full attempts $($full.Count)/12   short $($short.Count)/3   wall allowance remaining $([math]::Round($left/60,1)) min"
if ($controller.exit){Write-Output "Finished $($controller.exit) $($state.sha)"}
foreach($item in $book.items|Where-Object state -eq 'reserved'){
    $path=Join-Path $PSScriptRoot "local\$($item.label)"
    if(Test-Path -LiteralPath "$path\pid.json"){Get-Content -LiteralPath "$path\pid.json" -Raw}
    if(Test-Path -LiteralPath "$path\batch.log"){
        $fs=[System.IO.File]::Open("$path\batch.log",'Open','Read','ReadWrite')
        try{
            [void]$fs.Seek([math]::Max(0,$fs.Length-65536),'Begin')
            $r=[System.IO.StreamReader]::new($fs,[System.Text.Encoding]::ASCII)
            $r.ReadToEnd().Split([char]10) | Where-Object {$_ -match '^\s*\d+\s+0\.\d+\s+'} | Select-Object -Last 2
        }finally{$fs.Dispose()}
    }
}
Get-ChildItem local\queue-*.log |Sort-Object LastWriteTime -Descending|Select-Object -First 1|Get-Content -Tail 6
