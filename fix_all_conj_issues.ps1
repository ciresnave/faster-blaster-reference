# Comprehensive script to fix all remaining conj() issues in BLAS files
# Creates backups before modifying any files

param(
    [switch]$DryRun = $false
)

$ErrorActionPreference = "Stop"
$timestamp = Get-Date -Format "yyyyMMdd_HHmmss"
$backupDir = Join-Path $PSScriptRoot "backups\conj_fixes_$timestamp"

Write-Host "╔════════════════════════════════════════════════════╗" -ForegroundColor Cyan
Write-Host "║  Comprehensive BLAS conj() & Imaginary Unit Fix   ║" -ForegroundColor Cyan
Write-Host "╚════════════════════════════════════════════════════╝" -ForegroundColor Cyan
Write-Host ""

if (-not $DryRun) {
    New-Item -ItemType Directory -Path $backupDir -Force | Out-Null
    Write-Host "✓ Created backup directory: $backupDir" -ForegroundColor Green
}

$filesFixed = 0
$filesSkipped = 0

# Function to backup and fix a file
function Fix-File {
    param(
        [string]$FilePath,
        [scriptblock]$FixAction,
        [string]$Description
    )
    
    if (-not (Test-Path $FilePath)) {
        Write-Host "  ⚠ File not found: $FilePath" -ForegroundColor Yellow
        $script:filesSkipped++
        return
    }
    
    Write-Host "  Processing: $FilePath" -ForegroundColor Cyan
    
    # Backup file
    if (-not $DryRun) {
        $relativePath = $FilePath.Replace($PSScriptRoot + "\", "").Replace("\", "_")
        $backupPath = Join-Path $backupDir $relativePath
        Copy-Item $FilePath $backupPath -Force
        Write-Host "    ✓ Backed up to: $backupPath" -ForegroundColor Gray
    }
    
    # Read content
    $content = Get-Content $FilePath -Raw
    $originalContent = $content
    
    # Apply fixes
    $content = & $FixAction $content
    
    # Write if changed
    if ($content -ne $originalContent) {
        if ($DryRun) {
            Write-Host "    [DRY RUN] Would fix: $Description" -ForegroundColor Yellow
        } else {
            Set-Content $FilePath $content -NoNewline
            Write-Host "    ✓ Fixed: $Description" -ForegroundColor Green
        }
        $script:filesFixed++
    } else {
        Write-Host "    → No changes needed" -ForegroundColor Gray
    }
}

# Fix patterns for float complex (conjf)
$fixConjf = {
    param($content)
    
    # Fix conjf(x) → (__real__(x) - __imag__(x) * 1.0fi)
    $content = $content -replace 'conjf\(([^)]+)\)', '(__real__($1) - __imag__($1) * 1.0fi)'
    
    # Fix I * 0.0f → 1.0fi * 0.0f for float complex
    $content = $content -replace '\(0\.0f \+ I \* 0\.0f\)', '(0.0f + 1.0fi * 0.0f)'
    $content = $content -replace ' \+ 0\.0f \* I', ' + 0.0f * 1.0fi'
    
    return $content
}

# Fix patterns for double complex (conj)
$fixConj = {
    param($content)
    
    # Fix conj(x) → (__real__(x) - __imag__(x) * 1.0i)
    $content = $content -replace 'conj\(([^)]+)\)', '(__real__($1) - __imag__($1) * 1.0i)'
    
    # Fix I * 0.0 → 1.0i * 0.0 for double complex
    $content = $content -replace '\(0\.0 \+ I \* 0\.0\)', '(0.0 + 1.0i * 0.0)'
    $content = $content -replace ' \+ 0\.0 \* I\b', ' + 0.0 * 1.0i'
    
    return $content
}

# Fix missing includes/decorators
$fixIncludes = {
    param($content, $decorator)
    
    # Check if includes are present
    if ($content -notmatch '#include "\.\./\.\./\.\./include/blas_attributes\.h"') {
        # Find first #include and add after it
        if ($content -match '^(#include [^\n]+\n)') {
            $firstInclude = $Matches[1]
            $content = $content -replace [regex]::Escape($firstInclude), "$firstInclude#include `"../../../include/blas_attributes.h`"`n"
        }
    }
    
    if ($content -notmatch '#include "\.\./\.\./\.\./include/blas_complex\.h"' -and $content -notmatch '#include "blas_complex\.h"') {
        # Add blas_complex.h if not present
        if ($content -match '^(#include [^\n]+\n)') {
            $firstInclude = $Matches[1]
            $content = $content -replace [regex]::Escape($firstInclude), "$firstInclude#include `"../../../include/blas_complex.h`"`n"
        }
    }
    
    # Add decorator if missing (before void function)
    if ($decorator -and $content -notmatch $decorator) {
        $content = $content -replace '(\*/\s*\n)(void \w+_)', "`$1$decorator`n`$2"
    }
    
    return $content
}

Write-Host "`n📁 Fixing Level 1 BLAS files..." -ForegroundColor Cyan

# Level 1 float complex files
Fix-File "src\blas\level1\crot.c" {
    param($c)
    $c = & $fixConjf $c
    & $fixIncludes $c "BLAS_L1_KERNEL"
} "conjf() and imaginary units"

# Level 2 float complex files
Write-Host "`n📁 Fixing Level 2 BLAS float complex files..." -ForegroundColor Cyan

$level2FloatFiles = @(
    "cgemv.c", "chemv.c", "ctrmv.c", "ctrsv.c", "csbmv.c", "csymv.c"
)

foreach ($file in $level2FloatFiles) {
    Fix-File "src\blas\level2\$file" {
        param($c)
        $c = & $fixConjf $c
        & $fixIncludes $c "BLAS_L2_KERNEL"
    } "conjf(), imaginary units, and includes"
}

# Level 2 double complex files
Write-Host "`n📁 Fixing Level 2 BLAS double complex files..." -ForegroundColor Cyan

$level2DoubleFiles = @(
    "zgemv.c", "zhemv.c", "ztrmv.c", "ztrsv.c", "zsbmv.c", "zsymv.c", "zhpr.c"
)

foreach ($file in $level2DoubleFiles) {
    Fix-File "src\blas\level2\$file" {
        param($c)
        $c = & $fixConj $c
        & $fixIncludes $c "BLAS_L2_KERNEL"
    } "conj(), imaginary units, and includes"
}

# Level 3 float complex files
Write-Host "`n📁 Fixing Level 3 BLAS float complex files..." -ForegroundColor Cyan

$level3FloatFiles = @(
    "chemm.c", "cherk.c", "cher2k.c", "csyrk.c", "csyr2k.c", "ctrmm.c", "ctrsm.c"
)

foreach ($file in $level3FloatFiles) {
    Fix-File "src\blas\level3\$file" {
        param($c)
        $c = & $fixConjf $c
        & $fixIncludes $c "BLAS_L3_KERNEL"
    } "conjf(), imaginary units, and includes"
}

# Level 3 double complex files
Write-Host "`n📁 Fixing Level 3 BLAS double complex files..." -ForegroundColor Cyan

$level3DoubleFiles = @(
    "zhemm.c", "zherk.c", "zher2k.c", "zsyrk.c", "zsyr2k.c", "ztrmm.c", "ztrsm.c"
)

foreach ($file in $level3DoubleFiles) {
    Fix-File "src\blas\level3\$file" {
        param($c)
        $c = & $fixConj $c
        & $fixIncludes $c "BLAS_L3_KERNEL"
    } "conj(), imaginary units, and includes"
}

# Summary
Write-Host "`n╔════════════════════════════════════════════════════╗" -ForegroundColor Cyan
Write-Host "║                   Summary                          ║" -ForegroundColor Cyan
Write-Host "╚════════════════════════════════════════════════════╝" -ForegroundColor Cyan
Write-Host "Files modified: $filesFixed" -ForegroundColor Green
Write-Host "Files skipped: $filesSkipped" -ForegroundColor Yellow

if (-not $DryRun) {
    Write-Host "`n📦 All backups saved to: $backupDir" -ForegroundColor Cyan
    
    # Create manifest
    $manifest = @{
        Timestamp = $timestamp
        FilesModified = $filesFixed
        FilesSkipped = $filesSkipped
        BackupDirectory = $backupDir
    }
    $manifest | ConvertTo-Json | Set-Content (Join-Path $backupDir "manifest.json")
}

Write-Host "`n✅ Done!" -ForegroundColor Green

