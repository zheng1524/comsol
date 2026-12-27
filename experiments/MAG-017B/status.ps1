. "$PSScriptRoot\env.ps1"
& $py -B progress.py
Get-ChildItem -LiteralPath $dir -File -Filter '*.log' | Sort-Object LastWriteTime -Descending | Select-Object -First 3 Name,LastWriteTime,Length
