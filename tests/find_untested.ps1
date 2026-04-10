$appendix = Get-Content "C:\Users\cires\OneDrive\Documents\projects\faster-blaster\FASTER-BLASTER-OPERATIONS-LIST-APPENDIX.md"
$ops = $appendix | Where-Object { $_ -match "^[a-z0-9_]+$" } | ForEach-Object { $_.Trim() }

$test_files = Get-ChildItem -Path "C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\tests" -Recurse -Filter "test_*.c"

$test_contents = $test_files | Get-Content -Raw

$missing_ops = @()
foreach ($op in $ops) {
    # Check if the exact operation name occurs in the test contents, typically as "op_" or "op"
    $regex = "\b$op\s*_"
    $found = $false
    foreach ($content in $test_contents) {
        if ($content -match $regex) {
            $found = $true
            break
        }
    }
    if (-not $found) {
        # Try cblas_ prefix or just plain string inside TEST_CASE
        $regex2 = "`"$op"
        $regex3 = "cblas_$op\b"
        foreach ($content in $test_contents) {
            if (($content -match $regex2) -or ($content -match $regex3)) {
                $found = $true
                break
            }
        }
    }
    if (-not $found) {
        $missing_ops += $op
    }
}

Write-Host "Total missing ops: $($missing_ops.Count)"
$missing_ops | Select-Object -First 30
