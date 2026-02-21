#!/usr/bin/env pwsh
<#
.SYNOPSIS
Add LAPACK_AUX decorator to remaining undecorated auxiliary files
#>

$lapackDir = "src/lapack/auxiliary"
$files = @(Get-ChildItem "$lapackDir/*.c" -ErrorAction SilentlyContinue | Where-Object { 
    $content = Get-Content $_.FullName -Raw
    !($content -match 'LAPACK_KERNEL|LAPACK_AUX')
})

Write-Host ""
Write-Host "=== LAPACK Auxiliary Final Decoration Pass ===" -ForegroundColor Cyan
Write-Host "Adding LAPACK_AUX to remaining undecorated auxiliary routines"
Write-Host "Files to process: $($files.Count)"
Write-Host ""

$decorated_count = 0

foreach ($file in $files) {
    $filePath = $file.FullName
    $fileName = $file.Name
    
    $content = Get-Content $filePath -Raw
    
    # Simple approach: if file doesn't have LAPACK_KERNEL or LAPACK_AUX, prepend LAPACK_AUX
    if (!($content -match 'LAPACK_KERNEL|LAPACK_AUX')) {
        # Check for includes first
        if ($content -match '#include') {
            # Find the last #include line and add after it
            $decorated = $content -replace '(#include.*?\n)', "`$1LAPACK_AUX `n", 1
        } else {
            # Otherwise prepend before everything
            $decorated = "LAPACK_AUX `n$content"
        }
        
        if ($decorated -ne $content) {
            Set-Content -Path $filePath -Value $decorated -Encoding UTF8
            $decorated_count++
            
            if ($decorated_count -le 10 -or $decorated_count % 50 -eq 0) {
                Write-Host "Processing: $fileName"
            }
        }
    }
}

Write-Host ""
Write-Host "=== Final Pass Complete ===" -ForegroundColor Cyan
Write-Host "Decorated: $decorated_count additional files"

