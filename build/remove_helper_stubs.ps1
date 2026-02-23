# =============================================================================
# RETIRED - DO NOT RUN
# =============================================================================
# This script was a one-shot cleanup tool used during initial test generation.
# It was found to be too aggressive: it deleted tests for valid LAPACK operations
# whose source files return non-void types (e.g. dlange_ returns double), and
# for driver stubs that define void ztrsm_() internally rather than the
# filename-matching function.
#
# Running this script again will delete valid tests. It is kept only as a
# historical record of what was done.
#
# If you genuinely need to audit helper-only files, use check_spec_coverage.py
# which does a read-only analysis.
# =============================================================================
Write-Error "RETIRED: This script is retained for historical reference only. Do not run it."
exit 1

<# ORIGINAL CODE (kept for reference, never execute)
$srcDirs = @(
  "C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\src\lapack\computational",
  "C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\src\lapack\auxiliary",
  "C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\src\lapack\drivers",
  "C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\src\lapack\decomposition"
)
$testDirs = @(
  "C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\tests\lapack_computational",
  "C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\tests\lapack_auxiliary",
  "C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\tests\lapack_drivers",
  "C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\tests\lapack_computational"
)

$removed = 0
for ($i = 0; $i -lt $srcDirs.Count; $i++) {
    $srcDir = $srcDirs[$i]
    $testDir = $testDirs[$i]
    foreach ($srcFile in Get-ChildItem $srcDir -Filter "*.c") {
        $base = $srcFile.BaseName
        # Read content to check for Fortran-style function definitions
        $content = Get-Content $srcFile.FullName -Raw -ErrorAction SilentlyContinue
        if (-not $content) { continue }
        # If the file has NO void name_( Fortran-style function, remove the test
        if ($content -notmatch 'void\s+\w+_\s*\(') {
            $testFile = Join-Path $testDir "test_${base}_basic.c"
            if (Test-Path $testFile) {
                Remove-Item $testFile -Force
                $removed++
                Write-Host "Removed test for $base"
            }
        }
    }
}
Write-Host "`nTotal removed: $removed non-Fortran helper test stubs"
#>
