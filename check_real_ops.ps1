$ops = @('gesvxx', 'posvxx', 'ppsvxx', 'pbsvxx', 'gglse', 'ggglm', 'sbevx', 'sbevd', 'geesx', 'gesdd', 'sygvx', 'sygvd', 'gges_', 'ggev_', 'gbmvx')
foreach ($op in $ops) {
    $files = Get-ChildItem -Recurse -Path src -Filter "*.c" -EA SilentlyContinue | Where-Object { $_.Name -match $op -and $_.Name -notmatch 'stub' }
    if ($files) { Write-Host "REAL: $op -> $($files.Name -join ', ')" }
    else { Write-Host "STUB ONLY: $op -> (no real source file)" }
}
