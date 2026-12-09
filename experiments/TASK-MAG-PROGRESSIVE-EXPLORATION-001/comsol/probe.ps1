param([string]$Name="InspectBeam", [Parameter(Mandatory=$true)][string]$Root, [string]$Suffix="")
$ErrorActionPreference="Stop"
[Console]::OutputEncoding=[Text.Encoding]::GetEncoding(936)
Push-Location $PSScriptRoot
$tag=$Name+$Suffix
$clock=[Diagnostics.Stopwatch]::StartNew()
$bin=Join-Path $Root "bin\win64"
$native=Join-Path $bin "comsolcompile.exe"
$nativeArgs=@("$Name.java")
# COMSOL's batch console can include host/license metadata. Store scientific diagnostics only.
function RunLocal($exe,$argv,$log) {
    $lines = & $exe @argv 2>&1
    $code = $LASTEXITCODE
    $clean = @($lines | ForEach-Object { $_.ToString() } | Where-Object {
        $_ -notmatch '(?i)license (number|file|path|server)|licensed to|FlexNet|license.dat|username|@[^ ]+\.(com|cn)|running on:|computer name|hostid|个插槽'
    })
    Set-Content -Value ($clean -join [Environment]::NewLine) -Encoding utf8 $log
    return $code
}
$compile=RunLocal $native $nativeArgs "$tag.compile.log"
$tcompile=$clock.Elapsed.TotalSeconds
$batch=$null
$compiled=$compile -eq 0 -and (Test-Path "$Name.class") -and !(Select-String -Quiet -Path "$tag.compile.log" -Pattern 'Compilation failed|编译错误')
if ($compiled) {
    $argsBatch=@("-np","1","-inputfile","$Name.class","-outputfile","$tag.mph","-nosave")
    if ($Name -ne 'InspectBeam') { $argsBatch=$argsBatch[0..5] }
    $batch=RunLocal (Join-Path $bin "comsolbatch.exe") $argsBatch "$tag.batch.log"
}
$verified=$false
if ($null -ne $batch -and $batch -eq 0) {
    $batchText=Get-Content -Raw -Encoding utf8 "$tag.batch.log"
    if ($Name -eq 'InspectBeam') { $verified=$batchText -match 'NODE load EdgeLoad' }
    else { $verified=($batchText -match '(?m)^BEAM_TIP 1(?:\.0+)? ') -and ($batchText -match '(?m)^BEAM_TIP 0(?:\.0+)? ') }
}
[pscustomobject]@{compile_exit=$compile; batch_exit=$batch; expected_output=$verified; compile_s=$tcompile; wall_s=$clock.Elapsed.TotalSeconds; file_version=(Get-Item (Join-Path $bin "comsolbatch.exe")).VersionInfo.FileVersion; batch_args=$argsBatch} | ConvertTo-Json | Set-Content -Encoding utf8 "$tag.timing.json"
Get-Content "$tag.timing.json"
Pop-Location
if ($compile -ne 0) {exit $compile}
if (!$verified) {exit 2}
exit $batch
