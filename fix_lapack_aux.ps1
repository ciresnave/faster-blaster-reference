#!/usr/bin/env pwsh
<#
.SYNOPSIS
Fix LAPACK auxiliary files that have LAPACK_KERNEL instead of LAPACK_AUX
#>

$lapackDir = "src/lapack/auxiliary"
$files = @(Get-ChildItem "$lapackDir/*.c" -ErrorAction SilentlyContinue)

Write-Host ""
Write-Host "=== LAPACK Auxiliary Decorator Fix ===" -ForegroundColor Cyan
Write-Host "Replacing LAPACK_KERNEL with LAPACK_AUX in auxiliary routines"
Write-Host ""

$fixed_count = 0

foreach ($file in $files) {
    $filePath = $file.FullName
    $fileName = $file.Name
    
    $content = Get-Content $filePath -Raw
    
    # Check if it has LAPACK_KERNEL (wrong) but should have LAPACK_AUX
    if ($content -match 'LAPACK_KERNEL\s+void') {
        Write-Host "Fixing: $fileName"
        
        # Replace LAPACK_KERNEL with LAPACK_AUX
        $fixed = $content -replace 'LAPACK_KERNEL\s+void', 'LAPACK_AUX void'
        
        Set-Content -Path $filePath -Value $fixed -Encoding UTF8
        $fixed_count++
        
        Write-Host "  ✅ Replaced LAPACK_KERNEL with LAPACK_AUX"
    }
}

Write-Host ""
Write-Host "=== Fix Complete ===" -ForegroundColor Cyan
Write-Host "Fixed: $fixed_count files"

