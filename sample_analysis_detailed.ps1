$files = @("zunmql.c", "cgbcon.c", "cgbequ.c", "cgehrd.c", "cgelqf.c", "cgeqlf.c", "cgerfs.c", "cgtcon.c", "cgtrfs.c", "cgttrf.c", "cgttrs.c", "chbtrf.c", "checon.c", "chegst.c", "cherfs.c", "chetrf.c", "chetri.c", "chetrs.c", "chpcon.c", "chprfs.c", "chptrf.c", "chptri.c", "chptrs.c", "cpbcon.c", "cpbequ.c", "cpbrfs.c", "cpocon.c", "cpoequ.c", "cporfs.c", "cppcon.c", "cppequ.c", "cpprfs.c", "cptcon.c", "cptrfs.c", "cpttrf.c", "cspcon.c", "csptrf.c", "csptri.c", "csptrs.c", "cstedc.c", "cstegr.c", "cstein.c", "csteqr.c", "csycon.c", "csygst.c", "csyrfs.c", "csytrd.c", "csytrf.c", "csytri.c", "csytri2.c", "csytrs.c", "ctbcon.c", "ctbrfs.c", "ctbtrs.c", "ctgevc.c", "ctgexc.c", "ctgsen.c", "ctgsja.c", "ctgsna.c", "ctgsy2.c", "ctgsyl.c", "ctpcon.c", "ctrcon.c", "ctrevc.c", "ctrrfs.c", "cungbr.c", "cunghr.c", "cunglq.c", "cungql.c", "cungqr.c", "cungrq.c", "cungtr.c", "cunmlq.c", "cunmql.c", "cunmqr.c", "dgbequ.c", "dpbcon.c", "dpbequ.c", "dpbrfs.c", "dpocon.c", "dporfs.c", "dppcon.c", "dppequ.c", "dpprfs.c", "dptcon.c", "dsbtrf.c", "dspcon.c", "dstegr.c", "dstevr.c", "dsycon.c", "dsygst.c", "dtbcon.c", "dtbrfs.c", "dtbtrs.c", "dtgevc.c", "dtgexc.c", "dtgsen.c", "dtgsja.c", "dtgsna.c", "dtgsy2.c", "dtgsyl.c", "dtpcon.c", "dtrcon.c", "dtrevc.c", "dtrrfs.c", "sgbequ.c", "spbcon.c", "spbequ.c", "spbrfs.c", "spocon.c", "sporfs.c", "sppcon.c", "sppequ.c", "spprfs.c", "sptcon.c", "spteqr.c", "ssbtrf.c", "sspcon.c", "ssprfs.c", "sstegr.c", "sstevr.c", "ssycon.c", "ssygst.c", "ssyrfs.c", "stbcon.c", "stbrfs.c", "stbtrs.c", "stgevc.c", "stgexc.c", "stgsen.c", "stgsja.c", "stgsna.c", "stgsy2.c", "stgsyl.c", "stpcon.c", "strcon.c", "strevc.c", "strrfs.c", "zgbcon.c", "zgbequ.c", "zgehrd.c", "zgelqf.c", "zgeqlf.c", "zgerfs.c", "zgtcon.c", "zgtrfs.c", "zgttrf.c", "zgttrs.c", "zhbtrf.c", "zhecon.c", "zhegst.c", "zherfs.c", "zhetrf.c", "zhetri.c", "zhetrs.c", "zhpcon.c", "zhptrf.c", "zhptri.c", "zhptrs.c", "zpbcon.c", "zpbequ.c", "zpbrfs.c", "zpocon.c", "zpoequ.c", "zporfs.c", "zppcon.c", "zppequ.c", "zpprfs.c", "zptcon.c", "zptrfs.c", "zpttrf.c", "zpttrs.c", "zspcon.c", "zsptrf.c", "zsptri.c", "zsptrs.c", "zstedc.c", "zstegr.c", "zstein.c", "zsteqr.c", "zsycon.c", "zsygst.c", "zsyrfs.c", "zsytrd.c", "zsytrf.c", "zsytri.c", "zsytrs.c", "ztbcon.c", "ztbrfs.c", "ztbtrs.c", "ztgevc.c", "ztgexc.c", "ztgsen.c", "ztgsja.c", "ztgsna.c", "ztgsy2.c", "ztgsyl.c", "ztpcon.c", "ztrcon.c", "ztrevc.c", "ztrrfs.c", "zungbr.c", "zunghr.c", "zunglq.c", "zungql.c", "zungqr.c", "zungrq.c", "zungtr.c", "zunmlq.c", "zunmql.c")

# Create sample set (every 4th file)
$samples = @()
$count = 0
foreach($f in $files) { 
    if ($count % 4 -eq 0) { $samples += $f }
    $count++ 
}

Write-Host "=== DETAILED FILE ANALYSIS ==="

$basePath = "src/lapack/computational/"
$results = @{
    FULL_IMPLEMENTATION = @()
    PLACEHOLDER = @()
    STUB = @()
}

$detailedResults = @()

foreach($file in $samples) {
    $path = Join-Path $basePath $file
    
    if (Test-Path $path) {
        $content = Get-Content $path -Raw
        $lines = $content -split "`n"
        $codeLines = ($lines | Where-Object { $_ -notmatch '^\s*(/|$)' }).Count
        
        # Count key patterns
        $hasLoops = $content -match "for\s*\(|while\s*\("
        $hasBlasCall = $content -match "cblas_|blas_|gemm|trsm|axpy|dot|scal"
        $hasReflector = $content -match "reflector|Householder|larfg|larf|ormqr|unmqr"
        $hasDecomp = $content -match "Compute|compute.*\(|LU|QR|Cholesky|Schur|eigenvalue"
        $isStub = $content -match "not yet implemented|TODO|FIXME" -or $codeLines -lt 50
        
        $category = "UNKNOWN"
        
        if ($codeLines -lt 50 -and ($content -match "not yet implemented" -or $content -match "return -999")) {
            $category = "STUB"
        }
        elseif ($hasLoops -and ($hasBlasCall -or $hasReflector -or $hasDecomp) -and $codeLines -gt 500) {
            $category = "FULL_IMPLEMENTATION"
        }
        elseif ($hasDecomp -and $codeLines -gt 300) {
            $category = "FULL_IMPLEMENTATION"
        }
        elseif ($codeLines -lt 300 -and $content -match "Compute" -and $hasLoops -eq $false) {
            $category = "PLACEHOLDER"
        }
        elseif ($content -match "rough estimate|zero.*output|not.*compute") {
            $category = "PLACEHOLDER"
        }
        else {
            $category = "FULL_IMPLEMENTATION"
        }
        
        $results[$category] += $file
        
        $detailedResults += [PSCustomObject]@{
            File = $file
            Category = $category
            CodeLines = $codeLines
            HasLoops = $hasLoops
            HasBLAS = $hasBlasCall
        }
    }
}

Write-Host ""
Write-Host "Detailed results:"
$detailedResults | Sort-Object Category | Format-Table File, Category, CodeLines -AutoSize

Write-Host ""
Write-Host "=== SUMMARY FROM SAMPLE ==="
Write-Host "Total sampled: $($samples.Count)"
Write-Host "FULL_IMPLEMENTATION: $($results.FULL_IMPLEMENTATION.Count) files"
Write-Host "PLACEHOLDER: $($results.PLACEHOLDER.Count) files"
Write-Host "STUB: $($results.STUB.Count) files"

if ($results.STUB.Count -gt 0) {
    Write-Host ""
    Write-Host "STUB files:"
    $results.STUB | ForEach-Object { Write-Host "  $_" }
}

Write-Host ""
Write-Host "=== EXTRAPOLATION TO ALL $($files.Count) FILES ==="
if ($samples.Count -gt 0) {
    $fullPct = ($results.FULL_IMPLEMENTATION.Count / $samples.Count) * 100
    $placePct = ($results.PLACEHOLDER.Count / $samples.Count) * 100
    $stubPct = ($results.STUB.Count / $samples.Count) * 100

    $estFull = [math]::Round($fullPct / 100 * $files.Count)
    $estPlace = [math]::Round($placePct / 100 * $files.Count)
    $estStub = [math]::Round($stubPct / 100 * $files.Count)

    Write-Host "Estimated FULL_IMPLEMENTATION: $estFull files ($([math]::Round($fullPct, 1))%)"
    Write-Host "Estimated PLACEHOLDER: $estPlace files ($([math]::Round($placePct, 1))%)"
    Write-Host "Estimated STUB: $estStub files ($([math]::Round($stubPct, 1))%)"
}

