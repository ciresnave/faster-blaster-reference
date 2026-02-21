$files = @("zunmql.c", "cgbcon.c", "cgbequ.c", "cgehrd.c", "cgelqf.c", "cgeqlf.c", "cgerfs.c", "cgtcon.c", "cgtrfs.c", "cgttrf.c", "cgttrs.c", "chbtrf.c", "checon.c", "chegst.c", "cherfs.c", "chetrf.c", "chetri.c", "chetrs.c", "chpcon.c", "chprfs.c", "chptrf.c", "chptri.c", "chptrs.c", "cpbcon.c", "cpbequ.c", "cpbrfs.c", "cpocon.c", "cpoequ.c", "cporfs.c", "cppcon.c", "cppequ.c", "cpprfs.c", "cptcon.c", "cptrfs.c", "cpttrf.c", "cspcon.c", "csptrf.c", "csptri.c", "csptrs.c", "cstedc.c", "cstegr.c", "cstein.c", "csteqr.c", "csycon.c", "csygst.c", "csyrfs.c", "csytrd.c", "csytrf.c", "csytri.c", "csytri2.c", "csytrs.c", "ctbcon.c", "ctbrfs.c", "ctbtrs.c", "ctgevc.c", "ctgexc.c", "ctgsen.c", "ctgsja.c", "ctgsna.c", "ctgsy2.c", "ctgsyl.c", "ctpcon.c", "ctrcon.c", "ctrevc.c", "ctrrfs.c", "cungbr.c", "cunghr.c", "cunglq.c", "cungql.c", "cungqr.c", "cungrq.c", "cungtr.c", "cunmlq.c", "cunmql.c", "cunmqr.c", "dgbequ.c", "dpbcon.c", "dpbequ.c", "dpbrfs.c", "dpocon.c", "dporfs.c", "dppcon.c", "dppequ.c", "dpprfs.c", "dptcon.c", "dsbtrf.c", "dspcon.c", "dstegr.c", "dstevr.c", "dsycon.c", "dsygst.c", "dtbcon.c", "dtbrfs.c", "dtbtrs.c", "dtgevc.c", "dtgexc.c", "dtgsen.c", "dtgsja.c", "dtgsna.c", "dtgsy2.c", "dtgsyl.c", "dtpcon.c", "dtrcon.c", "dtrevc.c", "dtrrfs.c", "sgbequ.c", "spbcon.c", "spbequ.c", "spbrfs.c", "spocon.c", "sporfs.c", "sppcon.c", "sppequ.c", "spprfs.c", "sptcon.c", "spteqr.c", "ssbtrf.c", "sspcon.c", "ssprfs.c", "sstegr.c", "sstevr.c", "ssycon.c", "ssygst.c", "ssyrfs.c", "stbcon.c", "stbrfs.c", "stbtrs.c", "stgevc.c", "stgexc.c", "stgsen.c", "stgsja.c", "stgsna.c", "stgsy2.c", "stgsyl.c", "stpcon.c", "strcon.c", "strevc.c", "strrfs.c", "zgbcon.c", "zgbequ.c", "zgehrd.c", "zgelqf.c", "zgeqlf.c", "zgerfs.c", "zgtcon.c", "zgtrfs.c", "zgttrf.c", "zgttrs.c", "zhbtrf.c", "zhecon.c", "zhegst.c", "zherfs.c", "zhetrf.c", "zhetri.c", "zhetrs.c", "zhpcon.c", "zhptrf.c", "zhptri.c", "zhptrs.c", "zpbcon.c", "zpbequ.c", "zpbrfs.c", "zpocon.c", "zpoequ.c", "zporfs.c", "zppcon.c", "zppequ.c", "zpprfs.c", "zptcon.c", "zptrfs.c", "zpttrf.c", "zpttrs.c", "zspcon.c", "zsptrf.c", "zsptri.c", "zsptrs.c", "zstedc.c", "zstegr.c", "zstein.c", "zsteqr.c", "zsycon.c", "zsygst.c", "zsyrfs.c", "zsytrd.c", "zsytrf.c", "zsytri.c", "zsytrs.c", "ztbcon.c", "ztbrfs.c", "ztbtrs.c", "ztgevc.c", "ztgexc.c", "ztgsen.c", "ztgsja.c", "ztgsna.c", "ztgsy2.c", "ztgsyl.c", "ztpcon.c", "ztrcon.c", "ztrevc.c", "ztrrfs.c", "zungbr.c", "zunghr.c", "zunglq.c", "zungql.c", "zungqr.c", "zungrq.c", "zungtr.c", "zunmlq.c", "zunmql.c")

# Create sample set (every 4th file)
$samples = @()
$count = 0
foreach($f in $files) { 
    if ($count % 4 -eq 0) { $samples += $f }
    $count++ 
}

Write-Host "=== SAMPLE ANALYSIS ==="
Write-Host "Total files listed: $($files.Count)"
Write-Host "Files sampled (every 4): $($samples.Count)"
Write-Host ""
Write-Host "Sampled files:"
$samples | ForEach-Object { Write-Host "  $_" }

# Now analyze each file
$basePath = "src/lapack/computational/"
$results = @{
    FULL_IMPLEMENTATION = @()
    PLACEHOLDER = @()
    STUB = @()
    NOT_FOUND = @()
}

foreach($file in $samples) {
    $path = Join-Path $basePath $file
    
    if (Test-Path $path) {
        $content = Get-Content $path -Raw
        
        # Check for STUB (empty, error only, or "not yet implemented")
        if ($content -match "not yet implemented|return -999|INFO = -999" -and $content.Length -lt 500) {
            $results.STUB += $file
        }
        # Check for PLACEHOLDER (validation but no computation)
        elseif ($content -match "Compute the" -and $content -match "zero|rough estimate" -and -not($content -match "for.*\{|loop|blas|BLAS|trsm|gemm")) {
            $results.PLACEHOLDER += $file
        }
        # Check for FULL_IMPLEMENTATION (has loops, BLAS calls, matrix ops)
        elseif ($content -match "for\s*\(|trsm|gemm|gerfs|reflector|Householder|QR|LU|Cholesky" -or $content.Length -gt 2000) {
            $results.FULL_IMPLEMENTATION += $file
        }
        else {
            $results.PLACEHOLDER += $file
        }
    } else {
        $results.NOT_FOUND += $file
    }
}

Write-Host ""
Write-Host "=== RESULTS FROM SAMPLE ==="
Write-Host "FULL_IMPLEMENTATION: $($results.FULL_IMPLEMENTATION.Count)"
Write-Host "PLACEHOLDER: $($results.PLACEHOLDER.Count)"
Write-Host "STUB: $($results.STUB.Count)"
Write-Host "NOT_FOUND: $($results.NOT_FOUND.Count)"

Write-Host ""
Write-Host "STUB files found:"
$results.STUB | ForEach-Object { Write-Host "  $_" }

Write-Host ""
Write-Host "=== EXTRAPOLATION TO ALL $($files.Count) FILES ==="
$fullPct = ($results.FULL_IMPLEMENTATION.Count / $samples.Count) * 100
$placePct = ($results.PLACEHOLDER.Count / $samples.Count) * 100
$stubPct = ($results.STUB.Count / $samples.Count) * 100

$estFull = [math]::Round($fullPct / 100 * $files.Count)
$estPlace = [math]::Round($placePct / 100 * $files.Count)
$estStub = [math]::Round($stubPct / 100 * $files.Count)

Write-Host "Estimated FULL_IMPLEMENTATION: $estFull files ($([math]::Round($fullPct, 1))%)"
Write-Host "Estimated PLACEHOLDER: $estPlace files ($([math]::Round($placePct, 1))%)"
Write-Host "Estimated STUB: $estStub files ($([math]::Round($stubPct, 1))%)"

