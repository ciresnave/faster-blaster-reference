$db = 'C:\Program Files\Microsoft Visual Studio\2022\Community\VC\Tools\MSVC\14.44.35207\bin\Hostx64\arm64\dumpbin.exe'
$out = & $db /EXPORTS build-extended\libfaster_blaster_reference.dll 2>&1
$lines = $out | Where-Object { $_ -match '^\s+\d+\s+[0-9A-F]+\s+[0-9A-F]+\s+' }
$names = $lines | ForEach-Object { if ($_ -match '\s+(\S+)\s*$') { $Matches[1] } }

Write-Host "=== cgesvxx / zgesvxx ==="
$names | Where-Object { $_ -match 'gesvxx' }

Write-Host "=== posvxx ==="
$names | Where-Object { $_ -match 'posvxx' }

Write-Host "=== gges (driver) ==="
$names | Where-Object { $_ -match '^[csdzCSDZ]gges' } | Select-Object -First 10

Write-Host "=== ggev ==="
$names | Where-Object { $_ -match '^[csdzCSDZ]ggev' } | Select-Object -First 10

Write-Host "=== gbmvx ==="
$names | Where-Object { $_ -match 'gbmvx' }
