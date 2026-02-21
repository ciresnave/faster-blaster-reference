# Preprocess and format complex BLAS files
# Step 1: Clean up malformed includes
# Step 2: Apply clang-format with LLVM style
# Step 3: Add C23 decorators

param(
    [string]$Level = "2",  # "2" for Level 2, "3" for Level 3
    [switch]$DryRun = $false
)

# Complex operations for Level 2
$Level2Ops = @("cgemv", "zgemv", "csymv", "zsymv", "chemv", "zhemv", "ctrmv", "ztrmv", "ctrsv", "ztrsv")
# Complex operations for Level 3
$Level3Ops = @("cgemm", "zgemm", "csymm", "zsymm", "chemm", "zhemm", "ctrmm", "ztrmm", "ctrsm", "ztrsm")

$Ops = if ($Level -eq "2") { $Level2Ops } else { $Level3Ops }
$Kernel = if ($Level -eq "2") { "BLAS_L2_KERNEL" } else { "BLAS_L3_KERNEL" }
$BasePath = "c:\Users\cires\OneDrive\Documents\projects\blas-lapack-reference\src\blas\level$Level"

Write-Host "=== Phase 2 Complex BLAS Preprocessing and Decoration ===" -ForegroundColor Cyan
Write-Host "Level: $Level"
Write-Host "Files to process: $($Ops.Count)"
Write-Host ""

foreach ($op in $Ops) {
    $file = "$BasePath\$op.c"
    if (-not (Test-Path $file)) {
        Write-Host "❌ $op.c - File not found"
        continue
    }

    Write-Host "Processing: $op.c" -ForegroundColor Green

    # Read the file
    $content = Get-Content $file -Raw

    # Check if Level 3 (already well-formatted with docblock)
    if ($Level -eq "3" -and $content -match '^\s*/\*\*') {
        Write-Host "  ℹ️  Already well-formatted (docblock detected)" -ForegroundColor Yellow
        
        # Just apply clang-format and add decorator
        $tempFile = "$file.tmp"
        Set-Content -Path $tempFile -Value $content -Encoding UTF8
        & clang-format -i -style=LLVM $tempFile 2>$null
        $formatted = Get-Content $tempFile -Raw
        $decorated = $formatted -replace '(\n)void\s+(\w+_)', "`$1$Kernel void `$2"
        
        if ($DryRun) {
            Write-Host "  [DRY RUN] Would add decorator"
        } else {
            Set-Content -Path $file -Value $decorated -Encoding UTF8
            $lineCount = ($decorated | Measure-Object -Line).Lines
            Write-Host "  ✅ Done - $lineCount lines, decorator added"
        }
        
        Remove-Item $tempFile -ErrorAction SilentlyContinue
        continue
    }

    # Step 1: Fix malformed includes (Level 2 and some Level 3)
    # Pattern: Comment on same line as #include, with duplicate includes
    # Extract comment first - handle both single-line and multi-line
    $commentMatch = $null
    
    # Try multi-line comment first (handles /* ... */ with newlines)
    if ($content -match '(?s)/\*\s*(.*?)\s*\*/') {
        $commentMatch = $matches[1].Trim()
        $commentMatch = $commentMatch -replace '\s+', ' '  # Normalize whitespace
    }

    if ($null -eq $commentMatch -or $commentMatch -eq '') {
        Write-Host "  ⚠️  Could not extract comment"
        continue
    }

    # Remove all include lines and comments, then rebuild properly
    # This regex captures everything from first #include to first function keyword
    $cleaned = $content `
        -replace '(?s)#include[^\n]*\n', '' `
        -replace '(?s)/\*[^*]*\*/', '' `
        -replace '\\s+void\s+', " void " `
        -replace '\s+', ' '

    # Reconstruct with clean includes and comment
    $reconstructed = @"
#include "blas_complex.h"
/* $commentMatch */
"@ + "`n" + ($cleaned -replace '^.*?void ', "void ")

    # Step 2: Format with clang-format
    $tempFile = "$file.tmp"
    Set-Content -Path $tempFile -Value $reconstructed -Encoding UTF8

    # Apply clang-format
    & clang-format -i -style=LLVM $tempFile 2>$null

    # Read formatted content
    $formatted = Get-Content $tempFile -Raw

    # Step 3: Add C23 decorator
    # Insert decorator before 'void functionname_'
    $decorated = $formatted -replace '(\n)void\s+(\w+_)', "`$1$Kernel void `$2"

    if ($DryRun) {
        Write-Host "  [DRY RUN] Would update with:"
        Write-Host "  Lines: $(($decorated | Measure-Object -Line).Lines)"
        Write-Host "  First 200 chars:"
        Write-Host "  $($decorated.Substring(0, [Math]::Min(200, $decorated.Length)))"
    } else {
        Set-Content -Path $file -Value $decorated -Encoding UTF8
        $lineCount = ($decorated | Measure-Object -Line).Lines
        Write-Host "  ✅ Done - $lineCount lines, decorator added"
    }

    Remove-Item $tempFile -ErrorAction SilentlyContinue
}

Write-Host ""
Write-Host "=== Preprocessing Complete ===" -ForegroundColor Cyan

