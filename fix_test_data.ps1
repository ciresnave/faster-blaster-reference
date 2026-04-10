$file = "c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\tests\test_lapack_computational.c"
$c = [System.IO.File]::ReadAllText($file, [System.Text.Encoding]::UTF8)
$orig = $c.Length

# Pattern: for tests with n=2, nrhs=1 that use b[0]=val1; b[1]=0; b[2]=val2; b[3]=0;
# and then check b[2] instead of b[1], we fix:
# 1. Change b init from row-major to column-major
# 2. Change assertion from b[2] to b[1]

# Each fix is: (identifier regex to find the right test, then targeted fix)

# --- CSYTRS ---
$c = $c -replace ('        b\[0\] = 8\.0f;\r?\n' +
                   '        b\[1\] = 0\.0f;\r?\n' +
                   '        b\[2\] = 6\.0f;\r?\n' +
                   '        b\[3\] = 0\.0f;\r?\n' +
                   '        int info = cblas_csytrs'),
                  ("        b[0] = 8.0f;`r`n" +
                   "        b[1] = 6.0f;`r`n" +
                   "        int info = cblas_csytrs")

$c = $c -replace 'REALPARTF\(b\[2\]\) > 1\.99f && REALPARTF\(b\[2\]\) < 2\.01f, "CSYTRS b\[1\*ldb\+0\] real \\u2248 2\.0"',
                  'REALPARTF(b[1]) > 1.99f && REALPARTF(b[1]) < 2.01f, "CSYTRS b[1] real approx 2.0"'
$c = $c -replace '"CSYTRS b\[0\*ldb\+0\] real \\u2248 2\.0"', '"CSYTRS b[0] real approx 2.0"'

# --- ZSYTRS ---
$c = $c -replace ('        b\[0\] = 8\.0;\r?\n' +
                   '        b\[1\] = 0\.0;\r?\n' +
                   '        b\[2\] = 6\.0;\r?\n' +
                   '        b\[3\] = 0\.0;\r?\n' +
                   '        int info = cblas_zsytrs'),
                  ("        b[0] = 8.0;`r`n" +
                   "        b[1] = 6.0;`r`n" +
                   "        int info = cblas_zsytrs")

$c = $c -replace 'REALPARTD\(b\[2\]\) > 1\.9999 && REALPARTD\(b\[2\]\) < 2\.0001, "ZSYTRS b\[1\*ldb\+0\] real \\u2248 2\.0"',
                  'REALPARTD(b[1]) > 1.9999 && REALPARTD(b[1]) < 2.0001, "ZSYTRS b[1] real approx 2.0"'
$c = $c -replace '"ZSYTRS b\[0\*ldb\+0\] real \\u2248 2\.0"', '"ZSYTRS b[0] real approx 2.0"'

# --- DGETRS ---
$c = $c -replace ('        b\[0\] = 8\.0;\r?\n' +
                   '        b\[1\] = 0\.0;\r?\n' +
                   '        b\[2\] = 6\.0;\r?\n' +
                   '        b\[3\] = 0\.0;\r?\n' +
                   '        int r1 = cblas_dgetrf'),
                  ("        b[0] = 8.0;`r`n" +
                   "        b[1] = 6.0;`r`n" +
                   "        int r1 = cblas_dgetrf")

$c = $c -replace 'b\[2\], 2\.0, 1e-10, "DGETRS b\[1\*ldb\] == 2\.0"', 'b[1], 2.0, 1e-10, "DGETRS b[1] == 2.0"'

# --- SGETRS ---
$c = $c -replace ('        b\[0\] = 8\.0f;\r?\n' +
                   '        b\[1\] = 0\.0f;\r?\n' +
                   '        b\[2\] = 6\.0f;\r?\n' +
                   '        b\[3\] = 0\.0f;\r?\n' +
                   '        int r1 = cblas_sgetrf'),
                  ("        b[0] = 8.0f;`r`n" +
                   "        b[1] = 6.0f;`r`n" +
                   "        int r1 = cblas_sgetrf")

$c = $c -replace 'b\[2\] > 1\.999f && b\[2\] < 2\.001f, "SGETRS b\[1\*ldb\] \\u2248 2\.0"',
                  'b[1] > 1.999f && b[1] < 2.001f, "SGETRS b[1] approx 2.0"'

# --- CGETRS ---
$c = $c -replace ('        b\[0\] = 8\.0f;\r?\n' +
                   '        b\[1\] = 0\.0f;\r?\n' +
                   '        b\[2\] = 6\.0f;\r?\n' +
                   '        b\[3\] = 0\.0f;\r?\n' +
                   '        int r1 = cblas_cgetrf'),
                  ("        b[0] = 8.0f;`r`n" +
                   "        b[1] = 6.0f;`r`n" +
                   "        int r1 = cblas_cgetrf")

$c = $c -replace 'REALPARTF\(b\[2\]\) > 1\.99f && REALPARTF\(b\[2\]\) < 2\.01f, "CGETRS b\[1\*ldb\] real \\u2248 2\.0"',
                  'REALPARTF(b[1]) > 1.99f && REALPARTF(b[1]) < 2.01f, "CGETRS b[1] real approx 2.0"'

# --- ZGETRS ---
$c = $c -replace ('        b\[0\] = 8\.0;\r?\n' +
                   '        b\[1\] = 0\.0;\r?\n' +
                   '        b\[2\] = 6\.0;\r?\n' +
                   '        b\[3\] = 0\.0;\r?\n' +
                   '        int r1 = cblas_zgetrf'),
                  ("        b[0] = 8.0;`r`n" +
                   "        b[1] = 6.0;`r`n" +
                   "        int r1 = cblas_zgetrf")

$c = $c -replace 'REALPARTD\(b\[2\]\) > 1\.9999 && REALPARTD\(b\[2\]\) < 2\.0001, "ZGETRS b\[1\*ldb\] real \\u2248 2\.0"',
                  'REALPARTD(b[1]) > 1.9999 && REALPARTD(b[1]) < 2.0001, "ZGETRS b[1] real approx 2.0"'

# --- DPOTRS ---
$c = $c -replace ('        b\[0\] = 8\.0;\r?\n' +
                   '        b\[1\] = 0\.0;\r?\n' +
                   '        b\[2\] = 6\.0;\r?\n' +
                   '        b\[3\] = 0\.0;\r?\n' +
                   '        int r1 = cblas_dpotrf'),
                  ("        b[0] = 8.0;`r`n" +
                   "        b[1] = 6.0;`r`n" +
                   "        int r1 = cblas_dpotrf")

$c = $c -replace 'b\[2\], 2\.0, 1e-10, "DPOTRS b\[1\*ldb\] == 2\.0"', 'b[1], 2.0, 1e-10, "DPOTRS b[1] == 2.0"'

# --- SPOTRS ---
$c = $c -replace ('        b\[0\] = 8\.0f;\r?\n' +
                   '        b\[1\] = 0\.0f;\r?\n' +
                   '        b\[2\] = 6\.0f;\r?\n' +
                   '        b\[3\] = 0\.0f;\r?\n' +
                   '        int r1 = cblas_spotrf'),
                  ("        b[0] = 8.0f;`r`n" +
                   "        b[1] = 6.0f;`r`n" +
                   "        int r1 = cblas_spotrf")

$c = $c -replace 'b\[2\] > 1\.999f && b\[2\] < 2\.001f, "SPOTRS b\[1\*ldb\] \\u2248 2\.0"',
                  'b[1] > 1.999f && b[1] < 2.001f, "SPOTRS b[1] approx 2.0"'

# --- CPOTRS ---
$c = $c -replace ('        b\[0\] = 8\.0f;\r?\n' +
                   '        b\[1\] = 0\.0f;\r?\n' +
                   '        b\[2\] = 6\.0f;\r?\n' +
                   '        b\[3\] = 0\.0f;\r?\n' +
                   '        int r1 = cblas_cpotrf'),
                  ("        b[0] = 8.0f;`r`n" +
                   "        b[1] = 6.0f;`r`n" +
                   "        int r1 = cblas_cpotrf")

$c = $c -replace 'REALPARTF\(b\[2\]\) > 1\.99f && REALPARTF\(b\[2\]\) < 2\.01f, "CPOTRS b\[1\*ldb\] real \\u2248 2\.0"',
                  'REALPARTF(b[1]) > 1.99f && REALPARTF(b[1]) < 2.01f, "CPOTRS b[1] real approx 2.0"'

# --- ZPOTRS ---
$c = $c -replace ('        b\[0\] = 8\.0;\r?\n' +
                   '        b\[1\] = 0\.0;\r?\n' +
                   '        b\[2\] = 6\.0;\r?\n' +
                   '        b\[3\] = 0\.0;\r?\n' +
                   '        int r1 = cblas_zpotrf'),
                  ("        b[0] = 8.0;`r`n" +
                   "        b[1] = 6.0;`r`n" +
                   "        int r1 = cblas_zpotrf")

$c = $c -replace 'REALPARTD\(b\[2\]\) > 1\.9999 && REALPARTD\(b\[2\]\) < 2\.0001, "ZPOTRS b\[1\*ldb\] real \\u2248 2\.0"',
                  'REALPARTD(b[1]) > 1.9999 && REALPARTD(b[1]) < 2.0001, "ZPOTRS b[1] real approx 2.0"'

# --- CHETRS ---
$c = $c -replace ('        b\[0\] = 8\.0f;\r?\n' +
                   '        b\[1\] = 0\.0f;\r?\n' +
                   '        b\[2\] = 6\.0f;\r?\n' +
                   '        b\[3\] = 0\.0f;\r?\n' +
                   '        int rc = cblas_chetrs'),
                  ("        b[0] = 8.0f;`r`n" +
                   "        b[1] = 6.0f;`r`n" +
                   "        int rc = cblas_chetrs")

$c = $c -replace 'REALPARTF\(b\[2\]\) > 1\.99f && REALPARTF\(b\[2\]\) < 2\.01f, "CHETRS b\[1\*ldb\+0\] real \\u2248 2\.0"',
                  'REALPARTF(b[1]) > 1.99f && REALPARTF(b[1]) < 2.01f, "CHETRS b[1] real approx 2.0"'

# --- ZHETRS ---
$c = $c -replace ('        b\[0\] = 8\.0;\r?\n' +
                   '        b\[1\] = 0\.0;\r?\n' +
                   '        b\[2\] = 6\.0;\r?\n' +
                   '        b\[3\] = 0\.0;\r?\n' +
                   '        int rc = cblas_zhetrs'),
                  ("        b[0] = 8.0;`r`n" +
                   "        b[1] = 6.0;`r`n" +
                   "        int rc = cblas_zhetrs")

$c = $c -replace 'REALPARTD\(b\[2\]\) > 1\.9999 && REALPARTD\(b\[2\]\) < 2\.0001, "ZHETRS b\[1\*ldb\+0\] real \\u2248 2\.0"',
                  'REALPARTD(b[1]) > 1.9999 && REALPARTD(b[1]) < 2.0001, "ZHETRS b[1] real approx 2.0"'

# --- SSYTRF+SSYTRS ---
$c = $c -replace 'float b\[4\] = \{6\.0f, 0\.0f, 6\.0f, 0\.0f\};\r?\n        int rc2 = cblas_ssytrs',
                  "float b[2] = {6.0f, 6.0f};`r`n        int rc2 = cblas_ssytrs"

$c = $c -replace 'b\[2\] > 1\.49f && b\[2\] < 1\.51f, "SSYTRF\+SSYTRS: x\[1\]',
                  'b[1] > 1.49f && b[1] < 1.51f, "SSYTRF+SSYTRS: x[1]'

# --- DSYTRF+DSYTRS ---
$c = $c -replace 'double b\[4\] = \{6\.0, 0\.0, 6\.0, 0\.0\};\r?\n        int rc2 = cblas_dsytrs',
                  "double b[2] = {6.0, 6.0};`r`n        int rc2 = cblas_dsytrs"

$c = $c -replace 'b\[2\], 1\.5, 1e-10, "DSYTRF\+DSYTRS: x\[1\] == 1\.5"',
                  'b[1], 1.5, 1e-10, "DSYTRF+DSYTRS: x[1] == 1.5"'

# --- Also fix the row-major comment blocks ---
$c = $c -replace ' \* row-major ldb=n: row i is at b\[i\*ldb\+col\]\.  b\[n\*ldb\] total\.',
                  ' * Column-major: B[col*ldb+row]. ldb >= n.'
$c = $c -replace 'Row-major layout with ldb=2, nrhs=1: row i is at b\[i\*ldb\+0\] = b\[i\*2\]\.\r?\n     \* Allocate b\[4\] so b\[0\] and b\[2\] hold RHS rows 0 and 1 respectively\.',
                  'Column-major layout: b[0] and b[1] hold first RHS column.'

# Write back
[System.IO.File]::WriteAllText($file, $c, [System.Text.Encoding]::UTF8)
$newLen = $c.Length
Write-Host "Done!  original=$orig  new=$newLen  diff=$($newLen - $orig)"
