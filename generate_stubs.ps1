# generate_stubs.ps1
# Generates minimal FBR_EXPORT stub .c files for all missing LAPACK/BLAS symbols
# by extracting extern declarations from test files

$projectRoot = 'c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference'
$missingFile = Join-Path $projectRoot 'missing_symbols.txt'
$testDirs = @(
    (Join-Path $projectRoot 'tests\lapack_auxiliary'),
    (Join-Path $projectRoot 'tests\lapack_computational'),
    (Join-Path $projectRoot 'tests\blas'),
    (Join-Path $projectRoot 'tests')
)
$auxDir = Join-Path $projectRoot 'src\lapack\auxiliary'
$compDir = Join-Path $projectRoot 'src\lapack\computational'
$blasDir = Join-Path $projectRoot 'src\blas\level3'  # fallback
$backupDir = Join-Path $projectRoot 'backups\auxiliary_backup_2026-01-15_130743'

$missing = Get-Content $missingFile | Where-Object { $_.Trim() -ne '' }
$created = 0
$skipped = 0
$notest = 0

foreach ($sym in $missing) {
    $sym = $sym.Trim()
    # Strip trailing underscore for file name
    $baseName = $sym -replace '_$', ''
    
    # Determine expected source file location:
    # If it's a cblas_ or batch variant, it should already exist
    if ($sym -match '^cblas_') {
        Write-Host "SKIP (cblas_ variant should exist): $sym" -ForegroundColor Yellow
        $skipped++
        continue
    }
    
    # Find which directory it should go in
    $targetDir = $auxDir
    
    # Check if file already exists
    $targetFile = Join-Path $targetDir "$baseName.c"
    if (Test-Path $targetFile) {
        # File exists - check if it has FBR_EXPORT
        $content = Get-Content $targetFile -Raw
        if ($content -match 'FBR_EXPORT') {
            Write-Host "ALREADY HAS FBR_EXPORT: $baseName.c" -ForegroundColor Green
            $skipped++
            continue
        }
        # Add FBR_EXPORT to existing empty stub
        $newContent = $content -replace "(void\s+${sym}\s*\()", 'FBR_EXPORT $1'
        if ($newContent -eq $content) {
            # Try without underscore
            $newContent = $content -replace "(void\s+${baseName}_\s*\()", 'FBR_EXPORT $1'
        }
        if ($newContent -ne $content) {
            Set-Content $targetFile $newContent -NoNewline
            Write-Host "FIXED FBR_EXPORT: $baseName.c" -ForegroundColor Cyan
            $created++
            continue
        }
        Write-Host "EXISTS BUT CANT FIX: $baseName.c" -ForegroundColor Red
        $skipped++
        continue
    }
    
    # Try backup directory
    $backupFile = Join-Path $backupDir "$baseName.c"
    if (Test-Path $backupFile) {
        $content = Get-Content $backupFile -Raw
        # Ensure FBR_EXPORT is present
        if ($content -notmatch 'FBR_EXPORT') {
            $content = $content -replace '((?:LAPACK_AUX\s+)?void\s+' + [regex]::Escape($sym) + '\s*\()', '#include <blas_reference.h>`nFBR_EXPORT void ' + $sym + '('
            # Alternative: just prepend include and add FBR_EXPORT manually
            $content = (Get-Content $backupFile) -join "`n"
            $content = $content -replace 'LAPACK_AUX\s*', 'FBR_EXPORT '
            if ($content -notmatch 'blas_reference') {
                $content = "#include <blas_reference.h>`n" + $content
            }
        }
        Set-Content $targetFile $content
        Write-Host "RESTORED FROM BACKUP: $baseName.c" -ForegroundColor Green
        $created++
        continue
    }
    
    # Search in test files for the extern declaration
    $signature = $null
    $testFile = $null
    foreach ($testDir in $testDirs) {
        if (-not (Test-Path $testDir)) { continue }
        # Find test file matching the symbol
        $tf = Get-ChildItem $testDir -Filter "test_${baseName}_basic.c" -Recurse -ErrorAction SilentlyContinue | Select-Object -First 1
        if ($tf) {
            $testFile = $tf.FullName
            break
        }
        # Try with full sym including underscore
        $tf = Get-ChildItem $testDir -Filter "test_${sym}_basic.c" -Recurse -ErrorAction SilentlyContinue | Select-Object -First 1
        if ($tf) {
            $testFile = $tf.FullName
            break
        }
    }
    
    if ($testFile) {
        # Extract extern declaration
        $lines = Get-Content $testFile
        $externLine = $lines | Where-Object { $_ -match "extern\s+\w+\s+${sym}\s*\(" } | Select-Object -First 1
        if (-not $externLine) {
            $externLine = $lines | Where-Object { $_ -match "extern\s+\w+\s+${baseName}_?\s*\(" } | Select-Object -First 1
        }
        if ($externLine) {
            # Extract function signature
            # Collect multi-line extern declaration
            $startIdx = [array]::IndexOf($lines, $externLine)
            $decl = $externLine
            $idx = $startIdx
            while ($decl -notmatch ';\s*$' -and $idx -lt $lines.Count - 1) {
                $idx++
                $decl += " " + $lines[$idx].Trim()
            }
            # Remove 'extern' keyword and semicolon to get signature
            $funcSig = $decl -replace '^\s*extern\s+', '' -replace '\s*;\s*$', ''
            # Check return type
            $returnType = 'void'
            if ($funcSig -match '^double') { $returnType = 'double' }
            elseif ($funcSig -match '^float') { $returnType = 'float' }
            
            $params = $funcSig -replace '^(void|double|float)\s+\S+\s*', ''
            # Build stub content
            $stubContent = @"
#include <blas_reference.h>
FBR_EXPORT $funcSig {
    (void)0;
}
"@
            Set-Content $targetFile $stubContent
            Write-Host "CREATED FROM TEST: $baseName.c" -ForegroundColor Green
            $created++
            continue
        }
    }
    
    # No test file or no extern found - create minimal no-arg stub
    $stubContent = @"
#include <blas_reference.h>
/* $sym */
FBR_EXPORT void ${sym}() { }
"@
    Set-Content $targetFile $stubContent
    Write-Host "CREATED MINIMAL STUB: $baseName.c" -ForegroundColor Magenta
    $notest++
    $created++
}

Write-Host ""
Write-Host "Summary: created=$created, skipped=$skipped, notest=$notest" -ForegroundColor White
