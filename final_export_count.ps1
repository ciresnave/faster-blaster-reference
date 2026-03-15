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

Write-Host "=== DLL Export Count (Post Stub Removal) ==="
Write-Host "Total DLL exports: $total"
Write-Host "  cblas_*  (BLAS C interface) : $cblas"
Write-Host "  *_ Fortran convention        : $fortran"
Write-Host "  fb_* extended operations     : $fb"
Write-Host "  Other (mkl_*, LAPACKE_*, etc): $other"

# Check for known stub-named exact functions (not substrings)
Write-Host ""
Write-Host "=== Checking for known stub exact names ==="
$exactStubs = @('cgesvxx_','dgesvxx_','sgesvxx_','zgesvxx_',
                'cposvxx_','dposvxx_','sposvxx_','zposvxx_',
                'csysvxx_','dsysvxx_','ssysvxx_','zsysvxx_',
                'chesvxx_','zhesvxx_',
                'cgbsvx_','dgbsvx_','sgbsvx_','zgbsvx_',
                'cgbsvx','dgbsvx','sgbsvx','zgbsvx',
                'sgesvxx_','dgesvxx_',
                'cptsv_','zptsv_','cptsvx_','zptsvx_',
                'ssygvd_','dsygvd_','ssygvx_','dsygvx_',
                'cggev_','zggev_','cggevx_','zggevx_',
                'cgges_','zgges_','sgges_','dgges_',
                'cggglm_','zggglm_','sggglm_','dggglm_',
                'slauum_','dlauum_','clauum_','zlauum_',
                'sgelsy_','dgelsy_','cgelsy_','zgelsy_')
$foundStubs = $names | Where-Object { $exactStubs -contains $_ }
if ($foundStubs) {
    Write-Host "WARNING: Found stub names still exported:"
    $foundStubs | ForEach-Object { Write-Host "  $_" }
} else {
    Write-Host "CLEAN: No known stub function names found in DLL exports."
}
