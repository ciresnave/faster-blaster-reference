$db = 'C:\Program Files\Microsoft Visual Studio\2022\Community\VC\Tools\MSVC\14.44.35207\bin\Hostx64\arm64\dumpbin.exe'
$dll = 'build-extended\libfaster_blaster_reference.dll'
$out = & $db /EXPORTS $dll 2>&1
$lines = $out | Where-Object { $_ -match '^\s+\d+\s+[0-9A-F]+\s+[0-9A-F]+\s+' }
$names = $lines | ForEach-Object {
    if ($_ -match '\s+(\S+)\s*$') { $Matches[1] }
}

$total = $names.Count
$cblas = ($names | Where-Object { $_ -like 'cblas_*' }).Count
$fortran = ($names | Where-Object { $_ -like '*_' -and $_ -notlike 'cblas_*' }).Count
$fb = ($names | Where-Object { $_ -like 'fb_*' }).Count
$other = $total - $cblas - $fortran - $fb

Write-Host "Total DLL exports: $total"
Write-Host "  cblas_*  : $cblas"
Write-Host "  *_ (Fortran): $fortran"
Write-Host "  fb_*     : $fb"
Write-Host "  Other    : $other"

# Check for known stub names
$stubPatterns = @('gbmvx', 'gesvxx', 'posvxx', 'ppsvxx', 'pbsvxx', 'clagge', 'cnstb', 'ccon2', 'tgsen', 'tgsja', 'gglse', 'ggglm', 'sbevx', 'sbevd', 'geesx', 'gesdd', 'sygv')
$anyFound = $false
foreach ($p in $stubPatterns) {
    $found = $names | Where-Object { $_ -match $p }
    if ($found) { Write-Host "FOUND STUB PATTERN '$p': $($found[0..4] -join ', ')"; $anyFound = $true }
}
if (-not $anyFound) { Write-Host "CLEAN: No stub-named exports found in DLL." }
