$auxDir = 'c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\src\lapack\auxiliary'
$fixed = 0
$files = Get-ChildItem $auxDir -Filter '*.c'
foreach ($f in $files) {
    $content = Get-Content $f.FullName -Raw
    if ($content -cmatch 'FBR_EXPORT\s+(void|double|float|int)') { continue }
    $newContent = [System.Text.RegularExpressions.Regex]::Replace(
        $content,
        '(?m)^(void|double|float|int)\s+([a-z][a-z0-9_]*_)\s*\(',
        'FBR_EXPORT $1 $2('
    )
    if ($newContent -ne $content) {
        Set-Content $f.FullName $newContent -NoNewline
        Write-Host "FIXED: $($f.Name)"
        $fixed++
    }
}
Write-Host "Total fixed: $fixed"
