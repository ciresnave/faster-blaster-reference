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
