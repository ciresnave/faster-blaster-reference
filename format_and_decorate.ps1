# Script to format complex BLAS files and apply C23 decorators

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

Write-Host "Processing Level $Level complex operations..."
Write-Host "Files to process: $($Ops.Count)"
Write-Host "Kernel macro: $Kernel"
if ($DryRun) { Write-Host "[DRY RUN - No changes will be made]" }
Write-Host ""

foreach ($op in $Ops) {
    $file = "$BasePath\$op.c"
    if (-not (Test-Path $file)) {
        Write-Host "❌ File not found: $file"
        continue
    }

    Write-Host "Processing: $op.c"
    
    # Read file
    $content = Get-Content $file -Raw
    
    # Detect file type and apply appropriate transformation
    
    if ($Level -eq "2") {
        # Level 2: Files have malformed includes/comments that need fixing
        
        # Different patterns in Level 2 files:
        # Pattern 1: #include "blas_complex.h" /* comment */ void
        # Pattern 2: #include "blas_complex.h"\n/* comment */ #include "blas_complex.h" ... void
        # Pattern 3: #include "blas_complex.h"\n/* comment */ #include "blas_complex.h"  void (double space)
        
        if ($content -match '(#include "blas_complex.h")\s*(?:/\*\s*(.+?)\s*\*/|/\*\s*(.+?)\s*\*/)\s*(?:#include.*?)*\s*void') {
            # Extract the comment
            $commentMatch = $content -match '/\*\s*(.+?)\s*\*/'
            $commentText = $matches[1]
            
            # Fix the pattern - don't include blas_attributes.h to avoid type conflicts
            # Use inline attribute instead
            $pattern = '(#include "blas_complex.h")\s*(?:/\* [^*]+ \*/|(?:\n)?(?:.*?#include.*?)*)\s*void'
            $replacement = "#include `"blas_complex.h`"`n/* $commentText */`n[[gnu::nothrow]] void"
            $newContent = $content -replace $pattern, $replacement
        }
        else {
            Write-Host "  ⚠️  Could not match any known pattern for Level 2"
            Write-Host "  First 150 chars: $($content.Substring(0, [Math]::Min(150, $content.Length)))"
            continue
        }
    }
    else {
        # Level 3: Mostly already properly formatted, just need decorator
        
        # Check if file has the malformed include pattern (like chemm, zhemm, etc.)
        if ($content -match '(#include "blas_complex.h")\s*(?:/\*\s*(.+?)\s*\*/|/\*\s*(.+?)\s*\*/)\s*(?:#include.*?)*\s*void') {
            # Malformed includes - fix them (no blas_attributes.h to avoid type conflicts)
            $commentMatch = $content -match '/\*\s*(.+?)\s*\*/'
            $commentText = $matches[1]
            
            $pattern = '(#include "blas_complex.h")\s*(?:/\* [^*]+ \*/|(?:\n)?(?:.*?#include.*?)*)\s*void'
            $replacement = "#include `"blas_complex.h`"`n/* $commentText */`n[[gnu::nothrow]] void"
            $newContent = $content -replace $pattern, $replacement
        }
        elseif ($content -match 'void\s+\w+_ref\s*\(') {
            # Already properly formatted - just add decorator before void (no include to avoid type conflicts)
            $pattern = '(\n)void(\s+\w+_ref\s*\()'
            $replacement = "`$1[[gnu::nothrow]] void`$2"
            $newContent = $content -replace $pattern, $replacement
        }
        else {
            Write-Host "  ⚠️  Could not match any known pattern for Level 3"
            Write-Host "  First 150 chars: $($content.Substring(0, [Math]::Min(150, $content.Length)))"
            continue
        }
    }
    
    # Step 2: Format with clang-format
    $tempFile = "$file.tmp"
    Set-Content -Path $tempFile -Value $newContent -Encoding UTF8
    
    # Apply clang-format
    & clang-format -i -style="{BasedOnStyle: LLVM, ColumnLimit: 100, IndentWidth: 4}" $tempFile 2>$null
    
    # Read formatted content
    $formattedContent = Get-Content $tempFile -Raw
    
    if ($DryRun) {
        Write-Host "  [Would update] - First 250 chars:"
        Write-Host "  $($formattedContent.Substring(0, [Math]::Min(250, $formattedContent.Length)))"
    } else {
        Set-Content -Path $file -Value $formattedContent -Encoding UTF8
        Write-Host "  ✅ Formatted and decorated"
    }
    
    Remove-Item $tempFile -ErrorAction SilentlyContinue
}

Write-Host ""
Write-Host "Done!"

