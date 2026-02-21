#!/usr/bin/env powershell
# Patch build.ninja to remove CMake-injected Windows DLL import library flags

param(
    [string]$BuildNinjaPath = "build.ninja"
)

if (-not (Test-Path $BuildNinjaPath)) {
    Write-Host "ERROR: $BuildNinjaPath not found"
    exit 1
}

$content = Get-Content -Path $BuildNinjaPath -Raw
$original = $content

# Pattern 1: Remove "-Wl,--out-implib,TARGETNAME.dll.a" anywhere in the file
# This is the main culprit causing linker errors
$content = $content -replace '-Wl,--out-implib,[^\s]+\.dll\.a', ''

# Pattern 2: Remove any remaining --major/minor-image-version flags
$content = $content -replace '-Wl,--major-image-version,[^\s]+', ''
$content = $content -replace '-Wl,--minor-image-version,[^\s]+', ''

# Pattern 3: Clean up extra whitespace (but carefully - only consecutive spaces)
$content = $content -replace ' {2,}', ' '

# Pattern 4: Clean up trailing spaces on lines
$content = $content -replace ' +$', ''

if ($content -ne $original) {
    Set-Content -Path $BuildNinjaPath -Value $content -Encoding ASCII
    Write-Host "[OK] Patched build.ninja"
    exit 0
} else {
    Write-Host "[INFO] No changes made to build.ninja"
    exit 0
}

