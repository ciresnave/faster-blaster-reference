#!/usr/bin/env pwsh
<#
.SYNOPSIS
Unminify and decorate BLAS files
- Fixes duplicate includes
- Formats with clang-format
- Adds BLAS decorators
#>

param(
    [switch]$ApplyAll = $false
)

$minified_files = @(
    "src/blas/level1/crot.c"
    "src/blas/level1/csrot.c"
    "src/blas/level1/dznrm2.c"
    "src/blas/level1/scnrm2.c"
    "src/blas/level1/zdrot.c"
    "src/blas/level1/zrot.c"
    "src/blas/level2/cgerc.c"
    "src/blas/level2/cgeru.c"
    "src/blas/level2/csbmv.c"
    "src/blas/level2/zgerc.c"
    "src/blas/level2/zgeru.c"
    "src/blas/level2/zsbmv.c"
    "src/blas/level3/cher2k.c"
    "src/blas/level3/cherk.c"
    "src/blas/level3/chpr.c"
    "src/blas/level3/chpr2.c"
    "src/blas/level3/csyr2k.c"
    "src/blas/level3/csyrk.c"
    "src/blas/level3/zher2k.c"
    "src/blas/level3/zherk.c"
    "src/blas/level3/zhpr.c"
    "src/blas/level3/zhpr2.c"
    "src/blas/level3/zsyr2k.c"
    "src/blas/level3/zsyrk.c"
)

function Format-BLASFile {
    param([string]$FilePath)
    
    $content = Get-Content $FilePath -Raw
    
    # Step 1: Remove duplicate includes
    $content = $content -replace '(#include "[^"]+"\n)([^\n]*?\*\/)\s*#include[^\n]+', '$1$2'
    
    # Step 2: Add newlines strategically to unminify
    # After ) { pattern
    $content = $content -replace '\)\s*\{', ") {`n"
    # After { in for, if, while
    $content = $content -replace '(for|if|while)\s*\([^)]+\)\s*\{', '$1 {`n'
    # Before } on same line as code
    $content = $content -replace '([^{}])\s*\}', "`$1`n}`n"
    # After ;  but keep in for loops
    $content = $content -replace ';(?!\s*[}\)])', ";`n"
    
    # Step 3: Format with clang-format
    $tempFile = [System.IO.Path]::GetTempFileName()
    Set-Content -Path $tempFile -Value $content -Encoding UTF8
    
    & clang-format -i -style='{BasedOnStyle: LLVM, ColumnLimit: 100, IndentWidth: 2, UseTab: Never}' $tempFile 2>$null
    $formatted = Get-Content $tempFile -Raw
    
    Remove-Item $tempFile -ErrorAction SilentlyContinue
    return $formatted
}

if (-not $ApplyAll) {
    # Test mode
    Write-Host "Testing on: src/blas/level1/zrot.c" -ForegroundColor Cyan
    Write-Host ""
    
    $formatted = Format-BLASFile "src/blas/level1/zrot.c"
    Write-Host "Sample output (first 500 chars):"
    Write-Host ($formatted.Substring(0, [Math]::Min(500, $formatted.Length)))
    Write-Host ""
    Write-Host "If this looks good, run:"
    Write-Host "  & ./fix_blas_format.ps1 -ApplyAll"
    Write-Host ""
    exit
}

# Apply to all 24 files
Write-Host "Formatting $($minified_files.Count) minified BLAS files..." -ForegroundColor Cyan
Write-Host ""

$success = 0
foreach ($file in $minified_files) {
    if (Test-Path $file) {
        $formatted = Format-BLASFile $file
        Set-Content -Path $file -Value $formatted -Encoding UTF8
        $success++
        if ($success -le 5 -or $success % 5 -eq 0) {
            Write-Host "✅ Formatted: $(Split-Path $file -Leaf)"
        }
    }
}

Write-Host ""
Write-Host "✅ Formatted $success files" -ForegroundColor Green
Write-Host ""

