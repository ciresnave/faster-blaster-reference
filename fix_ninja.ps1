# PowerShell script to fix Ninja rules after CMake generation
# Run this AFTER "cmake .. -G Ninja ..." completes

$rulesFile = "CMakeFiles/rules.ninja"
$buildFile = "build.ninja"

if (-not (Test-Path $rulesFile)) {
    Write-Host "❌ $rulesFile not found"
    exit 1
}

Write-Host "[FIX NINJA] Reading $rulesFile..."
$content = Get-Content $rulesFile -Raw

$original = $content

# Remove the DLL export flags from the C_EXECUTABLE_LINKER__test_gmp_precision_Release rule
$content = $content -replace '-Wl,--out-implib,\$TARGET_IMPLIB', ''
$content = $content -replace '-Wl,--major-image-version,0,--minor-image-version,0', ''

if ($content -ne $original) {
    Write-Host "[FIX NINJA] ✅ Found and removing DLL export flags..."
    Set-Content $rulesFile -Value $content -NoNewline
    Write-Host "[FIX NINJA] ✅ Ninja rules fixed!"
} else {
    Write-Host "[FIX NINJA] ⚠️  No DLL export flags found (may have already been fixed)"
}

# Show the fixed rule
Write-Host "`n[VERIFICATION] Fixed rule:"
Select-String "C_EXECUTABLE_LINKER__test_gmp_precision_Release" -Path $rulesFile -Context 0,2

