#!/usr/bin/env pwsh
<#
.SYNOPSIS
Preprocess LAPACK computational/auxiliary operations and add C23 decorators

.DESCRIPTION
Processes LAPACK operations to:
1. Format with clang-format
2. Add LAPACK_KERNEL decorator with [[gnu::nothrow]]

.PARAMETER Category
Computational or Auxiliary
#>

param(
    [ValidateSet("computational", "auxiliary")]
    [string]$Category = "computational",
    [switch]$DryRun = $false
)

# Determine LAPACK kernel macro based on category
$Kernel = if ($Category -eq "computational") { "LAPACK_KERNEL" } else { "LAPACK_AUX" }

# Get all LAPACK files
$lapackDir = "src/lapack/$Category"
if (!(Test-Path $lapackDir)) {
    Write-Host "❌ Directory not found: $lapackDir" -ForegroundColor Red
    exit 1
}

$files = @(Get-ChildItem "$lapackDir/*.c" -ErrorAction SilentlyContinue)
$fileCount = $files.Count

Write-Host ""
Write-Host "=== LAPACK $Category Preprocessing and Decoration ===" -ForegroundColor Cyan
Write-Host "Category: $Category"
Write-Host "Files to process: $fileCount"
Write-Host ""

foreach ($file in $files) {
    $filePath = $file.FullName
    $fileName = $file.Name
    
    Write-Host "Processing: $fileName"
    
    $content = Get-Content $filePath -Raw

    # Check if already decorated
    if ($content -match "$Kernel\s+void") {
        Write-Host "  ℹ️  Already decorated" -ForegroundColor Yellow
        continue
    }

    # Step 1: Apply clang-format
    $tempFile = "$filePath.tmp"
    Set-Content -Path $tempFile -Value $content -Encoding UTF8

    & clang-format -i -style=LLVM $tempFile 2>$null

    # Read formatted content
    $formatted = Get-Content $tempFile -Raw

    # Step 2: Add C23 decorator
    # Insert decorator before 'void functionname_'
    $decorated = $formatted -replace '(\n)void\s+(\w+_)', "`$1$Kernel void `$2"

    if ($DryRun) {
        Write-Host "  [DRY RUN] Would update with:"
        Write-Host "  Lines: $(($decorated | Measure-Object -Line).Lines)"
        Write-Host "  First 150 chars:"
        $preview = $decorated.Substring(0, [Math]::Min(150, $decorated.Length)) -replace '\n', ' '
        Write-Host "  $preview"
    } else {
        Set-Content -Path $filePath -Value $decorated -Encoding UTF8
        $lineCount = ($decorated | Measure-Object -Line).Lines
        Write-Host "  ✅ Done - $lineCount lines, decorator added"
    }

    Remove-Item $tempFile -ErrorAction SilentlyContinue
}

Write-Host ""
Write-Host "=== Preprocessing Complete ===" -ForegroundColor Cyan

