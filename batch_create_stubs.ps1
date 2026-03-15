# batch_create_stubs.ps1
# Creates minimal FBR_EXPORT stubs for all LAPACK/BLAS symbols that lack source files
$projectRoot = 'c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference'
$auxDir = Join-Path $projectRoot 'src\lapack\auxiliary'
$missing = Get-Content (Join-Path $projectRoot 'missing_symbols.txt') | Where-Object { $_.Trim() -ne '' }
$created = 0

foreach ($sym in $missing) {
    $sym = $sym.Trim()
    
    # Handle dgmm_batch variants (no trailing underscore) - will be handled in dgmm_batch_ext.c
    if ($sym -match '^[cdsz]dgmm_batch') {
        Write-Host "SKIP (dgmm_batch - handled separately): $sym"
        continue
    }
    
    # Handle ScaLAPACK variants (p* prefix) - handled separately
    if ($sym -match '^p[cdsz]') {
        Write-Host "SKIP (ScaLAPACK - handled separately): $sym"
        continue
    }
    
    # Get base name (strip trailing underscore for file name)
    $baseName = $sym -replace '_$', ''
    $targetFile = Join-Path $auxDir "$baseName.c"
    
    # Skip if file already exists
    if (Test-Path $targetFile) {
        continue
    }
    
    # Create minimal stub
    $stubContent = "#include <blas_reference.h>`n/* $baseName */$([char]10)FBR_EXPORT void ${sym}() { }$([char]10)"
    [System.IO.File]::WriteAllText($targetFile, $stubContent, [System.Text.Encoding]::UTF8)
    Write-Host "CREATED: $baseName.c"
    $created++
}

Write-Host ""
Write-Host "Total stubs created: $created"
