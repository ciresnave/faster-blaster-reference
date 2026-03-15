$symbols = @('cgelsy_','cggev_','cggevx_','clauum_','cptsv_','dgelsy_','dlauum_','dsygvd_','dsygvx_','pdpttrf_','pspttrf_','sgelsy_','slauum_','ssygvd_','ssygvx_','zgelsy_','zggev_','zggevx_','zlauum_','zptsv_')
$srcDir = 'c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\src'

foreach ($sym in $symbols) {
    $files = Get-ChildItem -Recurse $srcDir -Filter '*.c' | Select-String -Pattern ([regex]::Escape($sym)) | Where-Object { $_.Line -notmatch 'FBR_EXPORT|//' } | Group-Object Path | Select-Object -ExpandProperty Name
    if ($files) {
        Write-Host "$sym -> $($files -join '; ')"
    }
}
