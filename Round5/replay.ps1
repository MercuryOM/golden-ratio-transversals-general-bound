param([switch]$Quick)
$ErrorActionPreference = 'Stop'
Push-Location -LiteralPath $PSScriptRoot
try {
    $outdir = Join-Path $PSScriptRoot "recomputed"
    New-Item -ItemType Directory -Force -Path $outdir | Out-Null
    function Invoke-GeometryCover {
        param([string]$Name)
        $binary = Join-Path $outdir "$Name.exe"
        g++ -std=c++20 -O3 -Wall -Wextra -march=native -DVALIDATE -fsanitize=signed-integer-overflow -fsanitize-undefined-trap-on-error "$Name.cpp" -o $binary
        if ($LASTEXITCODE -ne 0) { throw "Compilation failed for $Name" }
        $log = Join-Path $outdir "$Name.log"
        $records = & $binary | ForEach-Object {
            if ($_ -notlike 'retain *') { Write-Host $_ }
            $_
        }
        if ($LASTEXITCODE -ne 0) {throw "Run failed for $Name"}
        $records | Set-Content -Encoding ascii -LiteralPath $log
    }
    Invoke-GeometryCover -Name control
    python -B ../Round4/check.py
    if ($LASTEXITCODE -ne 0) {throw "Local certificate failed"}
    if ($Quick) {
        python -B summarize.py
        if ($LASTEXITCODE -ne 0) {throw "Archive checks failed"}
        Write-Host "QUICK only. Global covers were not recomputed."
    } else {
        foreach ($name in @("refine","hole","shell")) { Invoke-GeometryCover -Name $name }
        python -B summarize.py $outdir
        if ($LASTEXITCODE -ne 0) {throw "Recomputed checks failed"}
    }
} finally {Pop-Location}
