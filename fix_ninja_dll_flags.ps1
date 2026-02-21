# Fix Ninja rule files to remove DLL import library generation for console executables
# This is necessary because vcpkg injects MSVC-style DLL stub generation flags
# even when using Clang for console exe creation

param(
    [string]$BuildDir = (Get-Location).Path
)

$RulesFile = Join-Path $BuildDir "CMakeFiles\rules.ninja"
$BuildFile = Join-Path $BuildDir "build.ninja"

if (!(Test-Path $RulesFile)) {
    Write-Host "[ERROR] rules.ninja not found at: $RulesFile"
    exit 1
}

Write-Host "[FIX] Fixing Ninja rule files to remove DLL import library generation..."

# Read rules.ninja
$RulesContent = Get-Content $RulesFile -Raw

# Remove DLL import library generation flags from the rule template
$FixedRules = $RulesContent -replace '-Wl,--out-implib,\$TARGET_IMPLIB\s*', '' `
                             -replace '-Wl,--major-image-version,0,--minor-image-version,0\s*', ''

# Write back
Set-Content $RulesFile $FixedRules -Encoding UTF8

Write-Host "[OK] rules.ninja fixed - DLL flags removed from rule template"

# Fix build.ninja to remove TARGET_IMPLIB variable
if (Test-Path $BuildFile) {
    $BuildContent = Get-Content $BuildFile -Raw
    
    # Remove all TARGET_IMPLIB lines (handle both Windows CRLF and Unix LF)
    $FixedBuild = $BuildContent -replace '^\s*TARGET_IMPLIB = [^\n]*[\r\n]+', ''
    
    Set-Content $BuildFile $FixedBuild -Encoding UTF8
    Write-Host "[OK] build.ninja fixed - TARGET_IMPLIB variables removed"
} else {
    Write-Host "[WARN] build.ninja not found - may be auto-regenerated"
}

Write-Host "[SUCCESS] Ninja files fixed successfully!"

