$dir = 'c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\src\lapack\drivers'
Get-ChildItem $dir -Filter '*.c' | ForEach-Object {
    $count = (Select-String -Path $_.FullName -Pattern '\*info = 0').Count
    if ($count -gt 0) {
        Write-Host "$($_.Name): $count stub lines"
    }
}
